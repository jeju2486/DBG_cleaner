"""Build a fresh, inspectable dataset without importing KOVAR."""
import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path
from time import perf_counter

from .graph import build
from .inputs import manifest
from .markers import catalogue, map_units
from .parallel import add_threads
from .alignment import cache
from .variation import filter_cache, thresholds, validate


def tsv(stream, header):
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(header)
    return writer.writerow


def uncertainty(out, graph):
    with (out / "uncertainty.tsv").open("x", encoding="utf8", newline="") as stream:
        emit = tsv(stream, ["sample", "contig", "record", "feature", "locus", "candidates", "reason"])
        for p in graph["paths"]:
            for g in p["occurrences"]:
                for reason in g["flags"]:
                    emit([p["sample"], p["contig"], g["id"], g["feature"], g["locus"],
                          ",".join(g["candidates"]), reason])
            for step in p["steps"]:
                if not step["edge"]:
                    emit([p["sample"], p["contig"], step["left"] + "," + step["right"],
                          "", "", "", step["reason"]])
        for r in graph["unplaced"]:
            emit([r["sample"], "", r.get("source", "panaroo"), r["token"], "", "", r["reason"]])


def matrices(out, graph, marker_calls, ambiguous):
    samples = graph["samples"]

    def write(name, features, positives):
        with (out / (name + ".tsv")).open("x", encoding="utf8", newline="") as stream:
            emit = tsv(stream, ["id", *samples])
            for key in sorted(features):
                yes = positives(key)
                emit([key, *(int(s in yes) for s in samples)])

    carriers = {key: locus["copies"] for key, locus in graph["loci"].items()}
    callable_at = {k: v["copies"].keys() - set(v["masked_carriers"]) for k, v in graph["loci"].items()}
    alleles, intervals = defaultdict(set), defaultdict(set)
    families = defaultdict(set)
    for path in graph["paths"]:
        sample = path["sample"]
        for g in path["occurrences"]:
            if len(g.get("families", [])) == 1:
                families[g["families"][0]].add(sample)
            if g["allele"]:
                alleles[g["allele"]].add(sample)
        for step in path["steps"]:
            iid = step["interval"]
            if iid and graph["intervals"][iid]["callable"]:
                intervals[iid].add(sample)

    def marker_mask(key):
        locus = graph["markers"][key]["locus"]
        return callable_at[locus] - (ambiguous.get(key, set()) - marker_calls[key])

    for record in graph["unplaced"]:
        if len(record["families"]) == 1:
            families[record["families"][0]].add(record["sample"])
    write("family_carriage", families, families.__getitem__)
    write("carriage", carriers, carriers.__getitem__)
    write("alleles", graph["alleles"], alleles.__getitem__)
    write("allele_callable", carriers, callable_at.__getitem__)
    write("markers", graph["markers"], marker_calls.__getitem__)
    write("marker_callable", graph["markers"], marker_mask)
    write("intervals", intervals, intervals.__getitem__)


def run(manifest_path, panaroo, out, unitigs=None, positions=None, anchors=None, threads=1,
        overview=None, analysis_root=None, maf=.05, min_call_rate=1.0, msa_dir=None):
    validate(maf, min_call_rate)
    if msa_dir is not None and not msa_dir.is_dir():
        raise ValueError(f"Missing alignment directory: {msa_dir}")
    if out.exists():
        raise FileExistsError(f"Choose a fresh output directory: {out}")
    graph, summary = build_graph(manifest(manifest_path), panaroo, out, unitigs, positions, anchors, threads)
    if analysis_root:
        started = perf_counter()
        print("Aligning callable alleles and filtering variants", flush=True)
        cache(graph, analysis_root / "alignments", msa_dir or panaroo / "aligned_gene_sequences", threads)
        summary["analysis"] = filter_cache(analysis_root / "alignments", analysis_root / "analysis",
                                           maf, min_call_rate)
        summary["analysis_seconds"] = round(perf_counter() - started, 6)
    (out / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf8")
    if overview:
        from .preview import render_cohort
        print("Writing cohort preview:", overview, flush=True)
        render_cohort(graph, overview, analysis_root)
    return summary


def build_graph(samples, panaroo, out, unitigs, positions, anchors, threads):
    start = perf_counter()
    units = catalogue(unitigs)
    graph = build(samples, panaroo, positions, anchors, threads)
    return write_graph(graph, samples, out, units, threads, start)


def write_graph(graph, samples, out, units, threads, start):
    out.mkdir(parents=True)
    with (out / "hits.tsv").open("x", encoding="utf8", newline="") as stream:
        emit = tsv(stream, ["sample", "contig", "start", "end", "origin", "unitig",
                            "strand", "status", "regions", "marker", "allele"])
        calls, ambiguous = map_units(graph, samples, units, emit)
    matrices(out, graph, calls, ambiguous)
    uncertainty(out, graph)
    with (out / "graph.json").open("x", encoding="utf8") as stream:
        json.dump(graph, stream, ensure_ascii=False, indent=2, sort_keys=True)
    summary = {k: len(graph[k]) for k in ("samples", "paths", "loci", "edges", "alleles",
                                         "intervals", "unitigs", "markers", "unplaced")}
    summary["occurrences"] = sum(len(p["occurrences"]) for p in graph["paths"])
    summary["unresolved_cds"] = sum(g["kind"] == "CDS" and not g["locus"]
                                    for p in graph["paths"] for g in p["occurrences"])
    summary["supported_steps"] = sum(len(e["support"]) for e in graph["edges"].values())
    summary["matcher"] = graph["matcher"]
    summary["sample_workers"] = min(threads, len(samples))
    audit = graph["anchoring"]
    summary["initial_anchors"] = len(audit["initial"])
    summary["retained_anchors"] = len(audit["retained"])
    if "species_map" in graph:
        summary.update(species_map=graph["species_map"], build_seconds=round(perf_counter() - start, 6))
        return graph, summary
    summary["refinement_rounds"] = len(audit["rounds"]) - 1
    expansion = audit["expansion"]
    summary["consensus_target_families"] = expansion["target_families"]
    summary["expansion_rounds"] = len(expansion["rounds"])
    summary["consensus_loci"] = expansion["promoted"]
    summary["consensus_assigned_cds"] = expansion["assigned"]
    summary["localized_unplaced"] = sum(bool(r.get("span")) for r in graph["unplaced"])
    summary["unverified_paths"] = sum(bool(p.get("unlocalized")) for p in graph["paths"])
    summary["recovered_cds"] = expansion["recovery"]["assigned"]
    summary["bracketed_competing_cds"] = expansion["recovery"]["competing"]
    summary["junction_traversals"] = len(audit["junctions"])
    summary["build_seconds"] = round(perf_counter() - start, 6)
    return graph, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", dest="manifest_path", type=Path, required=True,
                        help="Sample, assembly and GFF3 TSV")
    parser.add_argument("--panaroo", type=Path, required=True, help="Panaroo results directory")
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    parser.add_argument("--unitigs", type=Path, help="ID and sequence, optionally gzipped")
    parser.add_argument("--positions", type=Path, help="Reviewed sample/feature/position TSV")
    parser.add_argument("--anchors", type=Path, help="Optional initial core family names, one per line")
    add_threads(parser)
    thresholds(parser)
    parser.add_argument("--msa-dir", type=Path)
    try:
        args = parser.parse_args()
        print(json.dumps(run(**vars(args), analysis_root=args.out), indent=2))
    except (ValueError, OSError, csv.Error) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
