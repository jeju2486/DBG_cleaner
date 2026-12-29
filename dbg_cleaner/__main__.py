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
            emit([r["sample"], "", "panaroo", r["token"], "", "", r["reason"]])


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
        overview=None):
    start = perf_counter()
    if out.exists():
        raise FileExistsError(f"Choose a fresh output directory: {out}")
    samples = manifest(manifest_path)
    units = catalogue(unitigs)
    graph = build(samples, panaroo, positions, anchors, threads)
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
    summary["refinement_rounds"] = len(audit["rounds"]) - 1
    summary["junction_traversals"] = len(audit["junctions"])
    summary["build_seconds"] = round(perf_counter() - start, 6)
    (out / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf8")
    if overview:
        from .preview import render_cohort
        print("Writing cohort preview:", overview, flush=True)
        render_cohort(graph, overview)
    return summary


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
    try:
        print(json.dumps(run(**vars(parser.parse_args())), indent=2))
    except (ValueError, OSError, csv.Error) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
