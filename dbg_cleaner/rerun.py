"""Stage receipts and file-level ownership for the dataset runner."""
from contextlib import contextmanager
import hashlib
import json
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory


# Never remove a directory tree. Even a damaged receipt cannot select arbitrary paths.
PRODUCTS = {
    "demo": r"input/(manifest\.tsv|graph\.unitigs|[a-z]+[.](fa|gff)|panaroo/gene_(presence_absence|data)\.csv)",
    "manifest": r"manifest\.tsv",
    "projection": r"projection/(tables/[A-Za-z0-9_][A-Za-z0-9_.-]*|summary_projection|input_genome_rgp_to_spot)\.tsv",
    "carriage": r"carriage/(summary\.json|(samples|review|families|loci|path_associations|carriage_callable|carriage_states|carriage_sensitivity)\.tsv)",
    "graph": r"graph/(graph\.json|(hits|uncertainty|family_carriage|carriage|alleles|allele_callable|markers|marker_callable|intervals|locus_regions)\.tsv)",
    "alignments": r"alignments/(metadata\.json|alignment_index\.tsv|L[0-9a-f]{24}\.json)",
    "analysis": r"analysis/(settings\.json|(variants|patterns|pattern_masks|pattern_sources|profiles|profile_masks|profile_sources|locus_summary|sensitivity)\.tsv)",
    "summary": r"graph/summary\.json|run\.log",
    "preview": r"overview\.html|overview_data/[lu][0-9]+\.js",
    "families": r"(carriage|carriage_states|carriage_callable|association_callable|allele_callable|"
                r"copy_counts|families|allele_index|uncertain|regional_negative|sample_qc)\.tsv|alleles\.tsv\.gz",
}
PRODUCTS["families"] += r"|alignments\.zip|" + PRODUCTS["alignments"]
PRODUCTS["family_analysis"] = PRODUCTS["analysis"] + r"|summary\.json"
PRODUCTS["experimental"] = r"experimental/(summary\.json|(association_callable|carriage_states|evidence|samples)\.tsv)"
PRODUCTS["current"] = r"current/(summary\.json|(association_callable|carriage_states)\.tsv)"
DEPENDENTS = {
    "families": ("family_analysis", "experimental", "current"),
    "family_analysis": ("experimental", "current"),
    "experimental": ("current",),
    "projection": ("graph", "alignments", "analysis", "summary", "preview", "carriage"),
    "graph": ("alignments", "analysis", "summary", "preview", "carriage"),
    "alignments": ("analysis", "summary", "preview"),
    "analysis": ("summary", "preview"),
}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def signature(*values, sources=(), source_prefix=()):
    code = list(source_prefix) + [digest(Path(__file__).with_name(name)) for name in sources]
    return hashlib.sha256(json.dumps([values, code], sort_keys=True).encode()).hexdigest()


@contextmanager
def exclusive(out):
    """Use an OS lock released even if the worker exits unexpectedly."""
    if out.is_symlink() or out.resolve() == Path(out.resolve().anchor):
        raise ValueError(f"Unsafe output directory: {out}")
    out.mkdir(parents=True, exist_ok=True)
    lock = out / ".dbg-cleaner.lock"
    if lock.is_symlink():
        raise ValueError(f"Unsafe lock path: {lock}")
    with lock.open("a+b") as handle:
        try:
            if os.name == "nt":
                import msvcrt
                msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as error:
            raise ValueError(f"Could not lock run directory: {out}") from error
        yield


class Run:
    def __init__(self, out, species):
        self.root = out.resolve()
        self.path = self.root / ".dbg-cleaner.json"
        self.species = species
        self.stages = {}
        self.protected = set()
        if self.path.is_symlink():
            raise ValueError(f"Unsafe receipt path: {self.path}")
        if self.path.exists():
            data = json.loads(self.path.read_text(encoding="utf8"))
            if data.get("species") != species or data.get("format") != 1:
                raise ValueError(f"Different species or incompatible receipt in {out}")
            self.stages = data["stages"]
            for stage, entry in self.stages.items():
                for name in entry["files"]:
                    self.product(stage, name)

    def product(self, stage, name):
        if stage not in PRODUCTS or not re.fullmatch(PRODUCTS[stage], name):
            raise ValueError(f"Invalid output record: {stage} {name}")
        path = self.root / name
        if path.is_symlink() or path.resolve() != path or path in self.protected:
            raise ValueError(f"Refusing to modify input or linked path: {path}")
        return path

    def save(self):
        with TemporaryDirectory(dir=self.root) as tmp:
            path = Path(tmp) / "receipt"
            path.write_text(json.dumps(dict(format=1, species=self.species, stages=self.stages)),
                            encoding="utf8")
            path.replace(self.path)

    def matches(self, stage, key):
        entry = self.stages.get(stage)
        if not entry or entry["key"] != key or not entry["files"]:
            return False
        for name, expected in entry["files"].items():
            path = self.product(stage, name)
            if not path.is_file() or digest(path) != expected:
                return False
        print("Reusing", stage, flush=True)
        return True

    def discard(self, *stages):
        paths = [self.product(stage, name) for stage in stages
                 for name in self.stages.get(stage, {}).get("files", {})]
        for path in paths:
            path.unlink(missing_ok=True)
        for folder in {p.parent for p in paths if p.parent != self.root}:
            if folder.is_dir() and not any(folder.iterdir()):
                folder.rmdir()
        for stage in stages:
            self.stages.pop(stage, None)
        self.save()

    def publish(self, stage, key, folder, **metadata):
        """Install only files created in this private staging folder."""
        files = {p.relative_to(folder).as_posix(): digest(p)
                 for p in folder.rglob("*") if p.is_file()}
        previous = self.stages.get(stage, {})
        old = previous.get("files", {})
        for name in files:
            target = self.product(stage, name)
            if name not in old and target.exists():
                raise ValueError(f"Unmanaged file at {target}. Choose another OUT or move it first.")
        # Retire stale downstream results before installing a changed upstream stage.
        # Repairing a missing file with identical content preserves compatible stages.
        downstream = [s for s in DEPENDENTS.get(stage, ()) if s in self.stages]
        if downstream and (previous.get("key") != key or old != files):
            self.discard(*downstream)
        # A failed installation remains owned but cannot be mistaken for a cache hit.
        self.stages[stage] = dict(key=None, files=old | files)
        self.save()
        for name in old.keys() - files.keys():
            self.product(stage, name).unlink(missing_ok=True)
        for name in files:
            target = self.product(stage, name)
            target.parent.mkdir(parents=True, exist_ok=True)
            (folder / name).replace(target)
        self.stages[stage] = dict(key=key, files=files, **metadata)
        self.save()
