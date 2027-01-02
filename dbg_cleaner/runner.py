"""Check inputs, build a locus graph or reuse compatible stages."""
import argparse
import csv
from importlib.util import find_spec
import json
import os
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

from .__main__ import build_graph
from .alignment import cache
from .preview import render_cohort
from .reference import resolve_reference
from .rerun import Run, digest, exclusive, signature
from .inputs import check_sample, declared_circles, has_embedded_fasta, manifest, reader
from .parallel import add_threads, ordered_jobs
from .variation import filter_cache, thresholds, validate
from .synthetic import generate, RELOCATIONS


def require(path):
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"Missing or empty file: {path}")


def index(folder, suffixes, prokka_ids=None):
    result = {}
    if not folder.is_dir():
        return result
    for path in folder.rglob("*"):
        name = path.name.removesuffix(".gz")
        for suffix in suffixes:
            if name.endswith(suffix) and path.is_file():
                stem = name.removesuffix(suffix)
                # Never use one file for both a literal ID and a stripped ID.
                if prokka_ids and stem not in prokka_ids and stem.removesuffix("_prokka") in prokka_ids:
                    stem = stem.removesuffix("_prokka")
                result.setdefault(stem, []).append(path.absolute())
    return result


def unique(files, sample, kind):
    hits = files.get(sample, [])
    if len(hits) != 1:
        raise ValueError(f"{sample}: expected one {kind}, found {len(hits)}. Check input directories or set MANIFEST.")
    return hits[0]


def prepare(pan, units, gff_dir, assemblies, fallback, supplied, anchors, positions, output,
            threads=1, validate=False, prokka=False):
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
        prokka_ids = set(header[3:]) if prokka else None
        gffs = index(Path(gff_dir), (".gff3", ".gff"), prokka_ids)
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
                    fastas = index(Path(assemblies or fallback), (".fa", ".fna", ".fasta", ".fas"), prokka_ids)
                assembly = unique(fastas, sample, "assembly")
            samples[sample] = assembly, gff, declared_circles(gff) if prokka else set()
        if prokka:
            print("Circular contigs declared by GFF:", sum(len(c) for _, _, c in samples.values()))
        else:
            print("No circular contigs assumed. Use MANIFEST for explicit topology.")

    for assembly, gff, _ in samples.values():
        require(assembly)
        require(gff)
    print("Samples:", len(samples), "Panaroo:", pan, "Unitigs:", units)
    print("Using embedded GFF FASTA:", sum(a == g for a, g, _ in samples.values()), flush=True)
    if not output or validate:
        check_coordinates(samples, threads)
    if output and not supplied:
        with Path(output).open("x", encoding="utf8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample", "assembly", "gff", "circular"])
            for name, (assembly, gff, circles) in samples.items():
                writer.writerow([name, assembly, gff, ",".join(sorted(circles))])
    return samples


def check_coordinates(samples, threads):
    print("Checking coordinates with up to", min(len(samples), threads), "workers", flush=True)
    errors = list(filter(None, ordered_jobs(check_sample, samples.items(), threads, len(samples))))
    if errors:
        raise ValueError(f"{len(errors)} samples failed input checks.\n" + "\n".join(errors[:5]))


def option(key):
    value = os.getenv(key)
    return Path(value) if value else None


def execute(args):
    validate(args.maf, args.min_call_rate)
    root = option("ROOT") or Path.cwd()
    if args.stage == "carriage":
        from .carriage import audit
        if args.clean or args.re_run:
            raise ValueError("carriage reads a completed graph. Omit --clean and --re-run.")
        run = (option("OUT") or root / "dbg_cleaner_output" / args.species).resolve()
        target = (args.carriage_out or root / "dbg_audit" / (args.species + "-carriage")).resolve()
        if target.is_relative_to(run) or not (run/"graph/graph.json").is_file():
            raise ValueError("Expected an existing graph and a fresh destination outside the run")
        target.mkdir(parents=True, exist_ok=False)
        result, _, _ = audit(run, target, maf=args.maf)
        (target/"summary.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
        print(json.dumps(result["carriage_sensitivity"], indent=2))
        print("Carriage evidence:", target)
        return
    if getattr(args, "carriage_out", None):
        raise ValueError("--carriage-out requires the carriage stage")
    if args.msa_dir is not None and not args.msa_dir.is_dir():
        raise ValueError(f"Missing alignment directory: {args.msa_dir}")
    if args.stage == "check" and args.species != "demo":
        if args.clean or args.re_run:
            raise ValueError("--clean and --re-run require run or all")
        return dataset(args, root, None)
    out = option("OUT") or root / "dbg_cleaner_output" / args.species
    print("Run directory:", out, flush=True)
    with exclusive(out):
        dataset(args, root, Run(out, args.species))


def dataset(args, root, state):
    species = args.species
    demo = species == "demo"
    benchmark = species == "saureus_benchmark"
    out = state.root if state else None
    reference = None
    if args.reference:
        ref_path, reference = resolve_reference(args.reference, species, root)
        print("Reference chromosome:", ref_path, flush=True)

    base = root / f"panaroo_{species}_output"
    gffs = option("GFF_DIR")
    assemblies = option("ASSEMBLIES")
    if benchmark:
        gffs = gffs or root / species / "prokka_gffs"
        assemblies = assemblies or root / species / "filtered_fna"
    else:
        gffs = gffs or (base / "bakta" if (base / "bakta").is_dir() else base / "panaroo_gff")
    if demo:
        inputs = out / "input"
        key = signature(sources=["synthetic.py"])
        if not args.re_run or not state.matches("demo", key):
            with TemporaryDirectory(dir=out) as tmp:
                generate(Path(tmp) / "input", RELOCATIONS)
                state.publish("demo", key, Path(tmp))
        supplied = inputs / "manifest.tsv"
        pan = inputs / "panaroo"
        default_units = inputs / "graph.unitigs"
        anchors = positions = None
    else:
        supplied = option("MANIFEST")
        pan = option("PANAROO")
        if benchmark and not pan:
            tables = sorted(base.rglob("gene_presence_absence.csv"))
            if len(tables) != 1:
                raise ValueError(f"Found {len(tables)} gene_presence_absence.csv files under {base}. "
                                 "Set PANAROO to the benchmark directory containing the intended table.")
            pan = tables[0].parent
        pan = pan or base / species
        default_units = root / f"pangwes_{species}_output" / species / f"{species}_k61.unitigs"
        anchors, positions = option("ANCHORS"), option("POSITIONS")
    units = args.unitigs
    if args.with_unitigs:
        override = None if demo else option("UNITIGS")
        units = override if override and override != Path("-") else default_units

    inputs = (pan, units, gffs, assemblies, root / "assemblies" / species,
              supplied, anchors, positions)
    if not out:
        prepare(*inputs, None, args.threads, prokka=benchmark)
        print("Input paths, sample headings, contig IDs and coordinates checked. No graph built.")
        return
    with TemporaryDirectory(dir=out) as tmp:
        generated = Path(tmp) / "manifest.tsv"
        samples = prepare(*inputs, generated, args.threads, prokka=benchmark)
        manifest_path = supplied or generated
        msa = args.msa_dir or pan / "aligned_gene_sequences"
        msa_files = sorted(p for p in msa.glob("*") if p.is_file() and p.suffix in
                           {".fas", ".fasta", ".fa", ".aln"})
        files = {p for a, g, _ in samples.values() for p in (a, g)}
        extras = [pan / "gene_presence_absence.csv", pan / "gene_data.csv", units, positions, anchors]
        files.update(p for p in extras if p and p.exists())
        state.protected = {p.resolve() for p in [*files, *msa_files, manifest_path]}
        if reference:
            state.protected.add(ref_path.resolve())
        if supplied and supplied.resolve() == out / "manifest.tsv":
            # A previously generated manifest explicitly supplied as input is now user-owned.
            state.stages.pop("manifest", None)
            state.save()
        graph_key = signature(digest(manifest_path), [str(p) if p else None for p in extras],
                              [(str(p.absolute()), str(p.resolve()), digest(p)) for p in sorted(files)],
                              sources=["inputs.py", "graph.py", "anchors.py", "consensus.py",
                                       "markers.py", "__main__.py", "parallel.py"])
        previous = state.stages.get("graph", {})
        checked = args.re_run and previous.get("key") == graph_key and previous.get("checked")
        if args.stage == "all" and not checked:
            check_coordinates(samples, args.threads)
            checked = True
        if not args.re_run:
            print("Fresh build: clearing managed outputs for", species, flush=True)
            state.discard(*(s for s in state.stages if s != "demo"))
        if not supplied:
            key = digest(generated)
            if not state.matches("manifest", key):
                state.publish("manifest", key, Path(tmp))
        elif "manifest" in state.stages:
            state.discard("manifest")
    pipeline(state, args, graph_key, samples, pan, units, positions, anchors, bool(checked), msa, msa_files,
             reference)


def pipeline(state, args, graph_key, samples, pan, units, positions, anchors, checked, msa, msa_files,
             reference=None):
    graph = None
    out = state.root
    if not state.matches("graph", graph_key):
        print(f"Building graph with up to {args.threads} sample workers", flush=True)
        with TemporaryDirectory(dir=out) as tmp:
            graph, summary = build_graph(samples, pan, Path(tmp) / "graph", units,
                                         positions, anchors, args.threads)
            state.publish("graph", graph_key, Path(tmp), summary=summary, checked=checked)
    elif checked and not state.stages["graph"]["checked"]:
        state.stages["graph"]["checked"] = True
        state.save()

    finish_pipeline(state, args, graph_key, graph, msa, msa_files, reference)


def finish_pipeline(state, args, graph_key, graph, msa, msa_files, reference, *, refresh_preview=False):
    """Share alignment, filtering and visualization across graph sources."""
    import pymafft

    out = state.root

    def load_graph():
        nonlocal graph
        if graph is None:
            with (out / "graph" / "graph.json").open(encoding="utf8") as stream:
                graph = json.load(stream)
        return graph

    alignment_key = signature(graph_key, state.stages["graph"]["files"]["graph/graph.json"],
                              pymafft.__version__, [(str(p), digest(p)) for p in msa_files],
                              sources=["alignment.py"])
    if not state.matches("alignments", alignment_key):
        print("Aligning callable alleles", flush=True)
        with TemporaryDirectory(dir=out) as tmp:
            data = load_graph()
            start = perf_counter()
            cache(data, Path(tmp) / "alignments", msa, args.threads)
            state.publish("alignments", alignment_key, Path(tmp), seconds=perf_counter() - start)

    analysis_key = signature(alignment_key, state.stages["alignments"]["files"],
                             args.maf, args.min_call_rate, sources=["variation.py"])
    if not state.matches("analysis", analysis_key):
        print("Filtering variants", flush=True)
        with TemporaryDirectory(dir=out) as tmp:
            start = perf_counter()
            counts = filter_cache(out / "alignments", Path(tmp) / "analysis", args.maf, args.min_call_rate)
            state.publish("analysis", analysis_key, Path(tmp), counts=counts, seconds=perf_counter() - start)

    summary = dict(state.stages["graph"]["summary"])
    summary["analysis"] = state.stages["analysis"]["counts"]
    summary["analysis_seconds"] = round(sum(state.stages[s]["seconds"] for s in ("alignments", "analysis")), 6)
    report = json.dumps(summary, indent=2)
    key = signature(analysis_key, report)
    if not state.matches("summary", key):
        with TemporaryDirectory(dir=out) as tmp:
            (Path(tmp) / "graph").mkdir()
            (Path(tmp) / "graph" / "summary.json").write_text(report, encoding="utf8")
            (Path(tmp) / "run.log").write_text(report + "\n", encoding="utf8")
            state.publish("summary", key, Path(tmp))
    print(report)
    print("Summary:", out / "graph" / "summary.json")

    enabled = reference or args.species == "demo" or args.stage == "all" or os.getenv("PREVIEW") == "1"
    cohort_preview(state, graph, reference, enabled=enabled, force=refresh_preview)


def cohort_preview(state, graph, reference, *, enabled=True, force=False):
    """Publish the regional viewer independently of alignment and filtering."""
    out = state.root
    analysis = state.stages.get("analysis")
    source = analysis or state.stages.get("graph")
    inputs = ("analysis/settings.json", "analysis/locus_summary.tsv")
    if source:
        if analysis and force:
            for name in inputs:
                if not analysis["key"] or analysis["files"].get(name) != digest(out / name):
                    raise ValueError(f"Incomplete or changed regional preview input: {name}")
        key, files = source["key"], source["files"]
    else:
        # A manually moved run can lack its receipt. Never claim its files
        # or create a preview-only receipt in the regional run directory.
        analysis = all((out / name).is_file() for name in inputs)
        key, files = "untracked", {}
        if (out / "preview").is_symlink():
            raise ValueError(f"Unsafe preview directory: {out / 'preview'}")
        state = Run(out / "preview", state.species)
        state.root.mkdir(exist_ok=True)
    preview_key = signature(key, files, reference,
                            sources=["preview.py", "layout.py", "reference.py", "viewer.html"])
    if enabled:
        if force or not state.matches("preview", preview_key):
            print("Writing cohort preview", flush=True)
            if graph is None:
                with (out / "graph" / "graph.json").open(encoding="utf8") as stream:
                    graph = json.load(stream)
            elif force:
                # Match the locus order in the sorted graph.json on a fresh build.
                graph = dict(graph, loci=dict(sorted(graph["loci"].items())))
            with TemporaryDirectory(dir=state.root) as tmp:
                render_cohort(graph, Path(tmp) / "overview.html", out if analysis else None,
                              reference=reference)
                state.publish("preview", preview_key, Path(tmp))
        print("Preview:", state.root / "overview.html")
    elif "preview" in state.stages and state.stages["preview"]["key"] != preview_key:
        state.discard("preview")


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="ROOT defaults to the working directory. Override PANAROO, GFF_DIR, ASSEMBLIES, "
               "MANIFEST, UNITIGS, ANCHORS, POSITIONS or OUT in the environment. "
               "Use PREVIEW=1 for small datasets.")
    parser.add_argument("species", help="Dataset name or demo for the bundled example")
    parser.add_argument("stage", nargs="?", choices=("check", "run", "all", "carriage"), default="check",
                        help="check inputs, build, run all steps, or export carriage evidence from an existing graph")
    parser.add_argument("--carriage-out", type=Path, help="New directory for the read-only carriage stage")
    add_threads(parser)
    policy = parser.add_mutually_exclusive_group()
    policy.add_argument("--clean", action="store_true", help="Rebuild managed outputs (default)")
    policy.add_argument("--re-run", action="store_true", help="Reuse verified compatible stages")
    thresholds(parser)
    parser.add_argument("--msa-dir", type=Path, help="Existing per-family alignments")
    parser.add_argument("--reference", nargs="?", const="auto", metavar="FASTA",
                        help="Show reference coordinates. Download the species chromosome to "
                             "ROOT/assemblies/reference or supply a single chromosome FASTA.")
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
