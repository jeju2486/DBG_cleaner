"""Render a portable, offline inspection page for a locus graph."""
import argparse
import csv
import json
from array import array
from collections import defaultdict
from pathlib import Path
from statistics import median

from .layout import backbone, centre_distance
from .reference import project, read_reference
from .regions import windows


def regional_offsets(graph):
    """One fractional centre per single-copy isolate, oriented to the map."""
    axis = graph["map_axis"]
    anchors = set(graph["anchoring"]["retained"])
    starts = {f: span[0] for f, span in axis["positions"].items()}
    offsets = defaultdict(lambda: array("d"))
    lengths = defaultdict(lambda: array("I"))
    for path in graph["paths"]:
        for a, b, middle in windows(path, anchors):
            left, right = starts.get(a["family"]), starts.get(b["family"])
            if not middle or left is None or right is None or left == right:
                continue
            distance = centre_distance(a, b, path)
            for gene in middle:
                key = gene["locus"]
                if not key:
                    continue
                locus = graph["loci"][key]
                region = axis["regions"].get(locus["position"])
                if not region or locus["copies"].get(path["sample"]) != 1:
                    continue
                ends = region["left"], region["right"]
                offset = centre_distance(a, gene, path)
                if not 0 < offset < distance or ends not in ((left, right), (right, left)):
                    continue
                if ends == (right, left):
                    offset = distance - offset
                offsets[key].append(offset / distance)
                lengths[key].append(gene["end"] - gene["start"] + 1)
    return {k: (median(values), median(lengths[k])) for k, values in offsets.items()}


def panel_axis(graph):
    """Project observed within-interval fractions onto fixed panel landmarks."""
    axis = graph["map_axis"]
    n = axis["length"]
    half = {a: ((b-a) % n + 1)/2 for a, b, _ in axis["positions"].values()}
    offsets = regional_offsets(graph)
    positions, intervals = {}, {}
    for k, locus in graph["loci"].items():
        if locus["method"] == "landmark":
            span = axis["positions"].get(locus["family"])
            if span:
                a, b, strand = span
                length = (b-a) % n + 1
                positions[k] = dict(method="panel", start=a, end=(b-1)%n+1, strand=strand,
                                    centre=(a-1+length/2)%n, length=length)
        elif locus["position"] in axis["regions"]:
            example = axis["regions"][locus["position"]]
            a, b = example["left"], example["right"]
            # Unwrap starts first so overlapping landmarks with inverted
            # centres cannot accidentally span almost the entire chromosome.
            span = (b-a) % n + half[b] - half[a]
            if k not in offsets or not 0 < span < n:
                intervals[k] = [a, b]
                continue
            fraction, length = offsets[k]
            positions[k] = dict(method="region", start=a, end=b, length=length,
                                centre=(a-1 + half[a] + span * fraction) % n)
    return dict(name=axis["sample"]+" / "+axis["contig"], length=n,
                panel=True, positions=positions, intervals=intervals, ambiguous=list(intervals))


def write_html(graph, output):
    if graph["schema"] != "dbg-cleaner-1":
        raise ValueError("Unsupported graph schema")
    template = Path(__file__).with_name("viewer.html").read_text(encoding="utf8")
    payload = json.dumps(graph, separators=(",", ":")).replace("<", r"\u003c")
    with output.open("x", encoding="utf8") as stream:
        stream.write(template.replace("/*GRAPH_DATA*/", payload))


def render(dataset, output, reference=None):
    render_cohort(json.loads((dataset / "graph.json").read_text(encoding="utf8")), output,
                  inline=True, reference=reference)


def render_cohort(graph, output, analysis_root=None, inline=False, reference=None):
    """Write a compact offline index and load isolate coordinates on demand."""
    if output.exists():
        raise FileExistsError(f"Choose a new preview filename: {output}")
    folder = output.with_name(output.stem + "_data")
    embedded = {}
    if not inline:
        folder.mkdir()

    def part(name, data):
        if inline:
            embedded[name] = data
            return
        with (folder / (name + ".js")).open("x", encoding="utf8") as stream:
            stream.write("receivePart(" + json.dumps(name) + ",")
            json.dump(data, stream, separators=(",", ":"))
            stream.write(");\n")

    layout = backbone(graph)
    projection = project(graph, layout, reference) if reference else None
    if not reference and "map_axis" in graph:
        projection = panel_axis(graph)
    order = sorted(graph["loci"], key=lambda k: (graph["loci"][k]["family"], k))
    indices = {s: i for i, s in enumerate(graph["samples"])}
    coords = defaultdict(list)
    for path in graph["paths"]:
        sample = indices[path["sample"]]
        for g in path["occurrences"]:
            if g["locus"]:
                row = [sample, path["contig"], g["start"], g["end"], g["strand"]]
                if g["end"] > path["length"]:
                    row.append(path["length"])
                coords[g["locus"]].append(row)

    # The summary already counts retained sites and profiles independently.
    # Keep alignments, sequences and binary SNP patterns out of the viewer.
    summary = {}
    maf = None
    if analysis_root:
        analysis = analysis_root / "analysis"
        maf = json.loads((analysis / "settings.json").read_text(encoding="utf8"))["maf"]
        with (analysis / "locus_summary.tsv").open(encoding="utf8", newline="") as stream:
            summary = {r["locus"]: r for r in csv.DictReader(stream, delimiter="\t")}
    originals = defaultdict(int)
    for allele in graph["alleles"].values():
        originals[allele["locus"]] += 1

    loci = {}
    for i, key in enumerate(order):
        locus = graph["loci"][key]
        rows = coords.pop(key, [])
        row = summary[key] if analysis_root else {}
        loci[key] = dict(family=locus["family"], count=len(locus["copies"]),
                         profiles=int(row["retained_profiles"]) if "retained_profiles" in row else None,
                         retained=int(row["retained_sites"]) if row else None,
                         diversity=originals[key], part=f"l{i}", first=rows[0] if rows else None,
                         multiple=len(rows) > 1)
        if locus["method"] == "regional":
            loci[key]["region"] = locus["position"]
        part(f"l{i}", rows)

    # Preserve an example coordinate even when sharing just the HTML.
    arcs = [[[key, layout["positions"][key]["centre"], layout["positions"][key]["length"]]
             for slot in arc for key in slot] for arc in layout["arcs"]]
    write_html(dict(schema=graph["schema"], samples=graph["samples"], loci=loci,
                    folder=folder.name, embedded=embedded, arcs=arcs, widths=layout["widths"],
                    ambiguous=layout["ambiguous"], reference=projection, maf=maf), output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cohort", action="store_true", help="Use an existing run with graph/ and analysis/")
    parser.add_argument("--reference", type=Path, help="Local single chromosome FASTA")
    args = parser.parse_args()
    reference = read_reference(args.reference) if args.reference else None
    if args.cohort:
        with (args.dataset / "graph" / "graph.json").open(encoding="utf8") as stream:
            render_cohort(json.load(stream), args.output, args.dataset, reference=reference)
    else:
        render(args.dataset, args.output, reference=reference)
