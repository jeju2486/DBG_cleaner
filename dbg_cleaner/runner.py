"""Check dataset inputs or build a fresh locus graph with the installed package."""
import argparse
import csv
from datetime import datetime
from importlib.util import find_spec
import json
import os
from pathlib import Path
import re
import sys
import tempfile

from .__main__ import run
from .inputs import check_sample, has_embedded_fasta, manifest, reader
from .parallel import add_threads, ordered_jobs
from .variation import thresholds, validate
from .synthetic import generate, RELOCATIONS


def require(path):
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"Missing or empty file: {path}")


def index(folder, suffixes):
    result = {}
    if not folder.is_dir():
        return result
    for path in folder.rglob("*"):
        name = path.name.removesuffix(".gz")
        for suffix in suffixes:
            if name.endswith(suffix) and path.is_file():
                result.setdefault(name.removesuffix(suffix), []).append(path.absolute())
    return result


def unique(files, sample, kind):
    hits = files.get(sample, [])
    if len(hits) != 1:
        raise ValueError(f"{sample}: expected one {kind}, found {len(hits)}. Check input directories or set MANIFEST.")
    return hits[0]


def prepare(pan, units, gff_dir, assemblies, fallback, supplied, anchors, positions, output,
            threads=1, validate=False):
    """Check inputs and optionally save a manifest inferred from exact sample IDs."""
    family_table = Path(pan) / "gene_presence_absence.csv"
    require(family_table)
    with reader(family_table) as stream:
        header = [x.strip() for x in next(csv.reader(stream), [])]
    if not header or header[0] != "Gene" or len(set(header)) != len(header):
        raise ValueError(f"Invalid or duplicate Panaroo headings in {family_table}")
    for option in (anchors, positions):
        if option:
            require(Path(option))
    if units is not None:
        require(Path(units))
        if find_spec("ahocorasick") is None:
            print("Warning: slow marker search. Install the [fast] extra before a large run.", file=sys.stderr)

    if supplied:
        samples = manifest(Path(supplied))
        missing = samples.keys() - set(header)
        if missing:
            raise ValueError(f"Samples absent from Panaroo: {sorted(missing)[:5]}")
    else:
        if header[1:3] != ["Non-unique Gene name", "Annotation"] or len(header) < 4:
            raise ValueError("Cannot infer sample columns. Set MANIFEST to a sample/assembly/gff TSV.")
        print("GFF directory:", gff_dir)
        print("Assembly directory override:" if assemblies else "Assembly fallback:", assemblies or fallback)
        gffs = index(Path(gff_dir), (".gff3", ".gff"))
        fastas = None
        samples = {}
        for sample in header[3:]:
            gff = unique(gffs, sample, "GFF")
            # Embedded DNA uses the annotation's own contig IDs and coordinate system.
            stem = Path(gff.name.removesuffix(".gz")).stem
            local = [gff.with_name(stem + ext) for ext in (".fna", ".fna.gz")]
            local = [p for p in local if p.is_file()]
            if not assemblies and has_embedded_fasta(gff):
                assembly = gff
            elif not assemblies and len(local) == 1:
                assembly = local[0]
            else:
                if fastas is None:
                    fastas = index(Path(assemblies or fallback), (".fa", ".fna", ".fasta", ".fas"))
                assembly = unique(fastas, sample, "assembly")
            samples[sample] = assembly, gff, set()
        print("No circular contigs assumed. Use MANIFEST for explicit topology.")

    for assembly, gff, _ in samples.values():
        require(assembly)
        require(gff)
    print("Samples:", len(samples), "Panaroo:", pan, "Unitigs:", units)
    print("Using embedded GFF FASTA:", sum(a == g for a, g, _ in samples.values()), flush=True)
    if not output or validate:
        print("Checking coordinates with up to", min(len(samples), threads), "workers", flush=True)
        errors = list(filter(None, ordered_jobs(check_sample, samples.items(), threads, len(samples))))
        if errors:
            raise ValueError(f"{len(errors)} samples failed input checks.\n" + "\n".join(errors[:5]))
    if output and not supplied:
        with Path(output).open("x", encoding="utf8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample", "assembly", "gff", "circular"])
            for name, (assembly, gff, _) in samples.items():
                writer.writerow([name, assembly, gff, ""])


def option(key):
    value = os.getenv(key)
    return Path(value) if value else None


def execute(args):
    validate(args.maf, args.min_call_rate)
    species = args.species
    demo = species == "demo"
    root = option("ROOT") or Path.cwd()
    out = None
    if args.stage in ("run", "all") or demo:
        out = option("OUT")
        if out is None:
            parent = root / "dbg_cleaner_output" / species
            parent.mkdir(parents=True, exist_ok=True)
            out = Path(tempfile.mkdtemp(prefix=datetime.now().strftime("%Y%m%d-%H%M%S-"), dir=parent))
        else:
            out.mkdir(parents=True, exist_ok=False)
        print("Run directory:", out, flush=True)

    base = root / f"panaroo_{species}_output"
    gffs = option("GFF_DIR") or (base / "bakta" if (base / "bakta").is_dir() else base / "panaroo_gff")
    if demo:
        inputs = out / "input"
        generate(inputs, RELOCATIONS)
        supplied = inputs / "manifest.tsv"
        pan = inputs / "panaroo"
        default_units = inputs / "graph.unitigs"
        anchors = positions = None
    else:
        supplied = option("MANIFEST")
        pan = option("PANAROO") or base / species
        default_units = root / f"pangwes_{species}_output" / species / f"{species}_k61.unitigs"
        anchors, positions = option("ANCHORS"), option("POSITIONS")
    units = args.unitigs
    if args.with_unitigs:
        override = None if demo else option("UNITIGS")
        units = override if override and override != Path("-") else default_units

    generated = out / "manifest.tsv" if out else None
    prepare(pan, units, gffs, option("ASSEMBLIES"), root / "assemblies" / species,
            supplied, anchors, positions, generated, args.threads, validate=args.stage == "all")
    if not out:
        print("Input paths, sample headings, contig IDs and coordinates checked. No graph built.")
        return

    graph = out / "graph"
    preview = demo or args.stage == "all" or os.getenv("PREVIEW") == "1"
    overview = out / "overview.html" if preview else None
    print(f"Building graph with up to {args.threads} sample workers", flush=True)
    summary = run(supplied or generated, pan, graph, units, positions, anchors,
                  threads=args.threads, overview=overview, analysis_root=out,
                  maf=args.maf, min_call_rate=args.min_call_rate, msa_dir=args.msa_dir)
    report = json.dumps(summary, indent=2)
    print(report)
    print("Summary:", graph / "summary.json")
    (out / "run.log").write_text(report + "\n", encoding="utf8")
    if overview:
        print("Preview:", overview)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="ROOT defaults to the working directory. Override PANAROO, GFF_DIR, ASSEMBLIES, "
               "MANIFEST, UNITIGS, ANCHORS, POSITIONS or OUT in the environment. "
               "Use PREVIEW=1 for small datasets.")
    parser.add_argument("species", help="Dataset name or demo for the bundled example")
    parser.add_argument("stage", nargs="?", choices=("check", "run", "all"), default="check",
                        help="check inputs (default), run the builder, or all for checks, build and preview")
    add_threads(parser)
    thresholds(parser)
    parser.add_argument("--msa-dir", type=Path, help="Existing per-family alignments")
    markers = parser.add_mutually_exclusive_group()
    markers.add_argument("--with-unitigs", action="store_true",
                         help="Map markers using UNITIGS or the default dataset catalogue")
    markers.add_argument("--unitigs", type=Path, metavar="PATH",
                         help="Enable mapping with this unitig catalogue")
    markers.add_argument("--no-unitigs", action="store_true", help="Skip unitig mapping (default)")
    args = parser.parse_args()
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", args.species):
        parser.error("Invalid dataset name")
    try:
        execute(args)
    except (ValueError, OSError, csv.Error) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
