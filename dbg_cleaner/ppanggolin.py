"""Train a PPanGGOLiN map on each dataset's own assemblies and build its graph."""
import argparse
import csv
import json
from pathlib import Path
import re
from shutil import copyfile
from tempfile import TemporaryDirectory
from time import perf_counter

from . import carriage, eligibility, family, ppan_tool, regions
from .__main__ import write_graph
from .inputs import declared_circles, has_embedded_fasta, manifest
from .parallel import add_threads
from .preview import write_html
from .reference import resolve_reference
from .rerun import Run, digest, exclusive, signature
from .runner import check_coordinates, cohort_preview, finish_pipeline, index, option, unique
from .variation import thresholds, validate


def label(value):
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", value):
        raise ValueError(f"Invalid dataset, release or sample name: {value!r}")
    return value


def discover(root, species, supplied):
    if supplied:
        return manifest(supplied.resolve())
    benchmark = species == "saureus_benchmark"
    override = option("ASSEMBLIES")
    if benchmark:
        gffs = root/"saureus_benchmark/prokka_gffs"
        assemblies = root/"saureus_benchmark/filtered_fna"
    else:
        source = root/f"panaroo_{species}_output"
        gffs = source/"bakta" if (source/"bakta").is_dir() else source/"panaroo_gff"
        assemblies = root/"assemblies"/species
    gffs = option("GFF_DIR") or gffs
    assemblies = override or assemblies
    files = index(gffs.resolve(), (".gff3", ".gff"))
    fastas = index(assemblies.resolve(), (".fa", ".fna", ".fasta", ".fas"))
    if not files:
        raise ValueError(f"No GFF files in {gffs}. Supply a manifest.")
    samples = {}
    for name in sorted(files):
        gff = unique(files, name, "GFF")
        if not benchmark and not override and has_embedded_fasta(gff):
            assembly = gff
        else:
            if not benchmark and not override and name not in fastas:
                # Bakta may keep its FASTA next to the GFF.
                local = [gff.with_name(name + ext) for ext in (".fna", ".fna.gz")]
                fastas[name] = [p for p in local if p.is_file()]
            assembly = unique(fastas, name, "assembly")
        samples[name] = assembly, gff, declared_circles(gff)
    return samples


def fingerprints(samples):
    return {label(s): signature(digest(a), digest(g) if a != g else None, sorted(c))
            for s,(a,g,c) in samples.items()}


def dump(file, data):
    file.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf8")


def species_map(args, folder, samples, hashes):
    """Publish a new directory only after the entire panel has succeeded."""
    training = "panel" if args.panel_manifest else "independent"
    file = folder/"map.json"
    if folder.exists():
        atlas = json.loads(file.read_bytes())
        expected = atlas.pop("id", None)
        if (atlas.get("schema") != "dbg-species-map-1" or signature(atlas) != expected or
                atlas["species"] != args.species or atlas.get("training", "panel") != training or
                atlas["version"] != args.map_version or digest(folder/"pangenome.h5") != atlas["h5"]):
            raise ValueError(f"Invalid or changed map {folder}. Choose a new --map-version.")
        atlas["id"] = expected
        if hashes != atlas["panel"]:
            raise ValueError(f"Training inputs differ from {file}. Choose a new --map-version.")
        if training == "independent" and ppan_tool.tool_version() != atlas["tool"]:
            raise ValueError(f"Use {atlas['tool']} or choose a new --map-version.")
        for name in hashes:
            if digest(folder/"tables"/f"{name}.tsv") != atlas["tables"][name]:
                raise ValueError(f"Changed map table for {name}. Choose a new --map-version.")
        print(f"Reusing {training} map:", file)
        return atlas

    if len(samples) < 2:
        raise ValueError("Training a map requires at least two genomes")
    print(f"Building {training} map from {len(samples)} genomes:", folder, flush=True)
    check_coordinates(samples, args.threads)
    folder.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=folder.parent) as tmp:
        work = Path(tmp)
        h5, tables = ppan_tool.prepare_tables(samples, work, args.threads)
        atlas = regions.learn(tables, samples)
        atlas.update(species=args.species, version=args.map_version, panel=hashes, training=training,
                     tool=(work/"version.txt").read_text().strip(), h5=digest(h5),
                     tables={s: digest(t) for s,t in tables.items()}, schema="dbg-species-map-1")
        atlas["id"] = signature(atlas)
        release = work/"release"
        (release/"tables").mkdir(parents=True)
        for s,t in tables.items():
            t.rename(release/"tables"/f"{s}.tsv")
        h5.rename(release/"pangenome.h5")
        dump(release/"map.json", atlas)
        release.rename(folder)
    print("Published", len(atlas["landmarks"]), "landmarks and", len(atlas["regions"]), "intervals:", file)
    return atlas


def project_tables(state, samples, hashes, atlas, folder, threads):
    key = signature(atlas["id"], list(hashes.items()), sources=["ppan_tool.py"])
    if not state.matches("projection", key):
        novel = {}
        with TemporaryDirectory(dir=state.root) as tmp:
            tmp = Path(tmp)
            products = tmp/"export/projection"
            dest = products/"tables"
            dest.mkdir(parents=True)
            for s, sources in samples.items():
                if s not in atlas["panel"]:
                    novel[s] = sources
                    continue
                # PPanGGOLiN rejects projecting a genome already in the panel.
                path = folder/"tables"/f"{s}.tsv"
                if atlas["panel"][s] != hashes[s] or digest(path) != atlas["tables"][s]:
                    raise ValueError(f"Panel sample {s} has conflicting inputs or table")
                copyfile(path, dest/path.name)
            if novel:
                if ppan_tool.tool_version() != atlas["tool"]:
                    raise ValueError(f"Use the map's PPanGGOLiN version: {atlas['tool']}")
                print("Projecting", len(novel), "genomes", flush=True)
                _, tables = ppan_tool.prepare_tables(novel, tmp, threads, folder/"pangenome.h5")
                for s,t in tables.items():
                    t.rename(dest/f"{s}.tsv")
                for name in ("summary_projection.tsv", "input_genome_rgp_to_spot.tsv"):
                    src = tmp/"projection"/name
                    if src.exists():
                        src.rename(products/name)
            state.publish("projection", key, tmp/"export", map_id=atlas["id"], inputs=hashes)
    return {s: state.root/"projection/tables"/f"{s}.tsv" for s in samples}


def write_catalogue(out, graph, atlas):
    sites = {v["id"]: v for v in atlas["regions"]}
    def entries():
        for k, locus in sorted(graph["loci"].items()):
            site = sites.get(locus["position"], {})
            example = site.get("example", {})
            yield dict(locus=k, family=locus["family"], region=locus["position"],
                       ends=json.dumps(site.get("ends", [])), panel_support=site.get("support", ""),
                       panel_example=example.get("sample", ""), contig=example.get("contig", ""),
                       left=example.get("left", ""), right=example.get("right", ""),
                       wraps=example.get("wrap", ""), map_id=atlas["id"])
    carriage.save(out/"locus_regions.tsv", entries())


def regional_key(state):
    """The family export does not change any regional writer or its inputs."""
    sources = ["regions.py", "graph.py", "inputs.py", "anchors.py", "__main__.py",
               "markers.py", "parallel.py"]
    projection = state.stages["projection"]
    # Previous runners signed their entire CLI as the first graph dependency.
    # Accept those exact keys only with identical projection and builder hashes.
    old = state.stages.get("graph", {}).get("key")
    if old:
        for cli in (
            "744b0755ae5c658154d9426c333c98b8efbc060bac5af24761257d194d11b34e",  # ed19446
            "e13ba7e00db1515d27306b6f086d7357b41bec5b8e204ee8570372dab42abea5",  # 09ab915
            "34236712ab8efc7ef9f4ffdb003305f0772a5bac0a3bdf600544745a69c16caf",  # fccef50
            "d13924ae89ebe36bbff933d87dbd2775b5c8f922768e5def6daa53724703d2d9",  # 677cae9
        ):
            if old == signature(projection, sources=sources, source_prefix=[cli]):
                return old
    return signature(projection, "regional-catalogue-v1", sources=sources)


def preview_reference(args):
    if args.reference:
        _, reference = resolve_reference(args.reference, args.species, args.root)
        return reference


def collection(args, state, folder, atlas, samples, hashes):
    print("Collection:", state.root, "Samples:", len(samples), flush=True)
    reference = preview_reference(args)
    tables = project_tables(state, samples, hashes, atlas, folder, args.threads)
    graph_key = regional_key(state)
    graph = None
    if not state.matches("graph", graph_key):
        start = perf_counter()
        with TemporaryDirectory(dir=state.root) as tmp:
            product = Path(tmp)/"graph"
            graph = regions.build(samples, tables, atlas, args.threads)
            _, summary = write_graph(graph, samples, product, {}, args.threads, start)
            write_catalogue(product, graph, atlas)
            state.publish("graph", graph_key, Path(tmp), summary=summary, checked=True)
        print("Regional graph:", json.dumps(summary, indent=2))
    if args.stage == "all":
        finish_pipeline(state, args, graph_key, graph, None, [], reference, refresh_preview=True)
    elif "summary" not in state.stages or not state.matches("summary", state.stages["summary"]["key"]):
        summary = state.stages["graph"]["summary"]
        with TemporaryDirectory(dir=state.root) as tmp:
            (Path(tmp)/"graph").mkdir()
            dump(Path(tmp)/"graph/summary.json", summary)
            state.publish("summary", signature(graph_key), Path(tmp))
    del graph
    key = signature(graph_key, state.stages.get("preview", {}).get("key"), args.maf,
                    sources=["carriage.py"])
    if not state.matches("carriage", key):
        with TemporaryDirectory(dir=state.root) as tmp:
            dest = Path(tmp)/"carriage"
            dest.mkdir()
            result, _, _ = carriage.audit(state.root, dest, maf=args.maf)
            result["map_id"] = atlas["id"]
            dump(dest/"summary.json", result)
            state.publish("carriage", key, Path(tmp))
    print("Carriage:", state.root/"carriage/carriage_states.tsv")


def flat_run(out, dataset, atlas, hashes):
    """Recognize manually moved results without adopting unrelated files."""
    state = Run(out, dataset)
    if not state.path.exists() and any((out/p).exists() for p in
                                       ("projection", "graph", "analysis", "carriage", "overview.html")):
        # A shell move using '*' leaves .dbg-cleaner.json in the previous folder.
        for old in (out/"independent"/"v1", out/"v1"/dataset):
            if not (old/state.path.name).is_file():
                continue
            previous = Run(old, dataset)
            projection = previous.stages.get("projection", {})
            if projection.get("map_id") != atlas["id"] or projection.get("inputs") != hashes:
                continue
            state.stages = previous.stages
            if all(stage.get("key") and state.matches(name, stage["key"])
                   for name, stage in state.stages.items()):
                state.save()
                print("Recovered matching receipt from", previous.path)
                break
        else:
            raise ValueError(f"Results in {out} have no matching .dbg-cleaner.json. "
                             "Restore the original receipt or use --collection NAME.")
    previous = state.stages.get("projection", {})
    if previous.get("map_id") and (previous["map_id"] != atlas["id"] or
                                   previous.get("inputs") != hashes):
        raise ValueError(f"{out} contains a different map or dataset. Existing results preserved. "
                         "Use --collection NAME for a separate run.")
    return state


def family_analysis(out, args):
    if args.experimental_eligibility:
        old = Run(out/"family", args.species).stages.get("families", {})
        if old.get("eligibility_sha256"):
            raise ValueError("Supply the previous --family-eligibility file or use a separate collection.")
    family.run(out, args)
    if args.experimental_eligibility:
        eligibility.compare(out / "family", args)
    root = out/"family"
    state = Run(root, args.species)
    source = root/"experimental" if args.experimental_eligibility else root
    report = json.loads((source/"summary.json").read_bytes())
    policy = "experimental" if args.experimental_eligibility else report["policy"]
    support = report["experimental"] if args.experimental_eligibility else report["family_association_support"]
    stage = "experimental" if args.experimental_eligibility else "family_analysis"
    key = signature(policy, state.stages[stage]["key"])
    if not state.matches("current", key):
        with TemporaryDirectory(dir=root) as tmp:
            current = Path(tmp)/"current"
            current.mkdir()
            for name in ("association_callable.tsv", "carriage_states.tsv"):
                copyfile(source/name, current/name)
            dump(current/"summary.json", dict(policy=policy, map_id=report["map_id"],
                 samples=report["samples"], maf=report["maf"], support=support))
            state.publish("current", key, Path(tmp))
    print("Selected family calls:", policy, root/"current", flush=True)


def family_view(out, args):
    """Reuse the freshly rendered regional geometry and isolate coordinate files."""
    state = Run(out, args.species)
    if not state.path.exists():
        state = Run(out/"preview", args.species)
    page = state.product("preview", "overview.html")
    data = page.read_text(encoding="utf8").partition("const graph=")[2]
    graph, _ = json.JSONDecoder().raw_decode(data.lstrip())
    root = out/"family"
    current = root/"current"
    report = json.loads((current/"summary.json").read_bytes())
    samples = graph["samples"]
    masks = carriage.matrix(current/"association_callable.tsv", samples)
    calls = carriage.matrix(root/"carriage.tsv", samples)
    families = {}
    for row in carriage.rows(root/"analysis/locus_summary.tsv"):
        k = row["locus"]
        families[row["family"]] = dict(count=(calls[k] & masks[k]).bit_count(),
            eligible=masks[k].bit_count(), profiles=int(row["retained_profiles"]),
            retained=int(row["retained_sites"]))
    represented = set()
    for locus in graph["loci"].values():
        name = locus["family"]
        locus.update(families[name])
        represented.add(name)
    graph.update(familyPolicy=report["policy"], maf=report["maf"],
                 unplacedFamilies=len(families.keys() - represented))
    with TemporaryDirectory(dir=state.root) as tmp:
        updated = Path(tmp)/page.name
        write_html(graph, updated)
        updated.replace(page)
    # Keep the geometry cache key used by the regional carriage audit.
    state.stages["preview"]["files"][page.name] = digest(page)
    state.save()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("species", help="neisseria, klebsiella, saureus, saureus_benchmark or a custom dataset")
    parser.add_argument("stage", choices=("map", "project", "family", "all"), nargs="?", default="all",
                        help="map, regional project, family from an existing run, or all including both analyses")
    policy = parser.add_mutually_exclusive_group()
    policy.add_argument("--experimental-eligibility", action="store_true",
                        help="Use estimated family eligibility (default, uncalibrated)")
    policy.add_argument("--conservative", action="store_true",
                        help="Require all known regions callable for family association support")
    policy.add_argument("--family-eligibility", type=Path, metavar="TSV",
                        help="Validated outcome-independent family/sample eligibility (family or all)")
    parser.add_argument("--re-run", action="store_true",
                        help="Resume family analysis and refresh overview.html from saved regional results")
    parser.add_argument("--compact", action="store_true",
                        help="Keep family alignments in a single reusable ZIP file")
    parser.add_argument("--map-version", default="v1")
    parser.add_argument("--collection", help="Name another collection within this dataset")
    parser.add_argument("--panel-manifest", type=Path,
                        help="Opt into fixed-panel projection instead of independent training")
    parser.add_argument("--manifest", type=Path, default=option("MANIFEST"),
                        help="Dataset assemblies and annotations for training and analysis")
    parser.add_argument("--reference", nargs="?", const="auto", metavar="FASTA")
    add_threads(parser)
    thresholds(parser)
    parser.set_defaults(maf=None, min_call_rate=None)
    args = parser.parse_args()
    try:
        if args.re_run:
            if args.stage not in ("family", "all"):
                raise ValueError("--re-run requires an existing regional run, not map or project")
            args.stage = "family"
        if args.compact and args.stage not in ("family", "all"):
            raise ValueError("--compact requires family or all")
        args.root = (option("ROOT") or Path.cwd()).resolve()
        dataset = label(args.species)
        version = label(args.map_version)
        name = label(args.collection or dataset)
        if args.panel_manifest:
            # Explicit fixed panels retain the original map layout.
            base = Path(dataset)/version
            result = base/name
        else:
            if option("PANEL_MANIFEST"):
                print("Ignoring PANEL_MANIFEST for independent training. Use --panel-manifest "
                      "explicitly for fixed-panel projection.", flush=True)
            # Keep even v1 away from all earlier shared maps and run receipts.
            base = Path(dataset)/"independent"
            if name != dataset:
                base = Path(dataset)/"independent-collections"/name
            base = result = base/version
        folder = args.root/"dbg_species_maps"/base
        flat = version == "v1" and name == dataset
        out = args.root/"dbg_ppanggolin_output"/(dataset if flat else result)
        if (args.family_eligibility or args.experimental_eligibility or args.conservative) and args.stage not in ("family", "all"):
            raise ValueError("Family eligibility requires family or all")
        args.experimental_eligibility = not (args.family_eligibility or args.conservative)
        settings = out/"analysis/settings.json"
        if args.re_run and (out/"family/analysis/settings.json").is_file():
            settings = out/"family/analysis/settings.json"
        defaults = json.loads(settings.read_bytes()) if args.stage == "family" and settings.exists() else {}
        if args.maf is None:
            args.maf = defaults.get("maf", .05)
        if args.min_call_rate is None:
            args.min_call_rate = defaults.get("min_call_rate", 1.0)
        validate(args.maf, args.min_call_rate)
        if args.stage == "family":
            if not (out/"carriage/summary.json").is_file():
                raise ValueError(f"No completed regional run in {out}. Run project or all first.")
            with exclusive(out):
                family_analysis(out, args)
                if args.re_run:
                    cohort_preview(Run(out, dataset), None, preview_reference(args), force=True)
                    family_view(out, args)
            return
        training = (manifest(args.panel_manifest.resolve()) if args.panel_manifest
                    else discover(args.root, dataset, args.manifest))
        hashes = fingerprints(training)
        samples = training
        if args.panel_manifest and args.stage != "map":
            samples = discover(args.root, dataset, args.manifest)
            check_coordinates(samples, args.threads)
        with exclusive(folder.parent/(".lock-" + args.map_version)):
            atlas = species_map(args, folder, training, hashes)
        if args.stage != "map":
            if args.panel_manifest:
                hashes = fingerprints(samples)
            with exclusive(out):
                state = flat_run(out, dataset, atlas, hashes) if flat else Run(out, dataset)
                state.protected = {p.resolve() for a,g,_ in samples.values() for p in (a,g)}
                collection(args, state, folder, atlas, samples, hashes)
                if args.stage == "all":
                    family_analysis(out, args)
                    family_view(out, args)
    except (ValueError, OSError, csv.Error) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
