"""Render a portable, offline inspection page for a small graph."""
import argparse
import csv
import json
from collections import defaultdict
from itertools import groupby
from pathlib import Path
from .layout import backbone


def write_html(graph, output):
    if graph["schema"] != "dbg-cleaner-1":
        raise ValueError("Unsupported graph schema")
    template = Path(__file__).with_name("viewer.html").read_text(encoding="utf8")
    payload = json.dumps(graph, separators=(",", ":")).replace("<", r"\u003c")
    with output.open("x", encoding="utf8") as stream:
        stream.write(template.replace("/*GRAPH_DATA*/", payload))


def render(dataset, output):
    render_cohort(json.loads((dataset / "graph.json").read_text(encoding="utf8")), output, inline=True)


def render_cohort(graph, output, analysis_root=None, inline=False):
    """Write a compact offline index and load allele details on demand."""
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
    order = sorted(graph["loci"], key=lambda k: (graph["loci"][k]["family"], k))
    missing = defaultdict(list)
    for r in graph["unplaced"]:
        missing[r["sample"]].append([r["token"], r["families"], r["reason"]])
    indices = {s: i for i, s in enumerate(graph["samples"])}
    carriers = defaultdict(lambda: defaultdict(set))
    markers = defaultdict(list)
    unresolved = 0
    for marker in graph["markers"].values():
        markers[marker["locus"]].append(marker)
    for i, (sample, paths) in enumerate(groupby(graph["paths"], lambda p: p["sample"])):
        assert graph["samples"][i] == sample
        coords, unknown = defaultdict(list), []
        for p in paths:
            for g in p["occurrences"]:
                key = g["locus"]
                row = [p["contig"], g["start"], g["end"], g["strand"], g["feature"]]
                if key:
                    coords[key].append(row + [g["allele"]])
                    if g["allele"]:
                        carriers[key][g["allele"]].add(i)
                elif g["kind"] == "CDS":
                    unresolved += 1
                    unknown.append(row + [g["family"], g["flags"]])
        part(f"u{i}", dict(coords=coords, unknown=unknown, unplaced=missing[sample]))

    loci = {}
    sites = defaultdict(list)
    profiles = defaultdict(list)
    has_profiles = False
    maf = None
    if analysis_root:
        analysis = analysis_root / "analysis"
        settings = json.loads((analysis / "settings.json").read_text(encoding="utf8"))
        maf = settings["maf"]
        has_profiles = "profile_definition" in settings
        if has_profiles:
            with (analysis / "profile_sources.tsv").open(encoding="utf8", newline="") as stream:
                for row in csv.DictReader(stream, delimiter="\t"):
                    profiles[row["locus"]].append([row["profile"], int(row["count"]),
                        int(row["callable"]), row["reason"], row["alleles"]])
        with (analysis / "variants.tsv").open(encoding="utf8", newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                sites[row["locus"]].append([int(row["column"]), row["counts"], row["maf"],
                                            row["reason"], row["pattern"], int(row["gaps"])])
    for i, key in enumerate(order):
        locus = graph["loci"][key]
        alleles = carriers.pop(key, {})
        loci[key] = dict(family=locus["family"], method=locus["method"], count=len(locus["copies"]),
                         masked=len(locus["masked_carriers"]), diversity=len(alleles), part=f"l{i}")
        variants = sites.pop(key, [])
        profile_rows = profiles.pop(key, [])
        if has_profiles:
            loci[key]["profiles"] = sum(row[3] == "retained" for row in profile_rows)
        loci[key]["patterns"] = len({s[4] for s in variants if s[4]})
        loci[key]["retained"] = sum(bool(s[4]) for s in variants)
        alignment = None
        if variants:
            alignment = json.loads((analysis_root / "alignments" / (key + ".json")).read_bytes())
        part(f"l{i}", dict(carriers=sorted(indices[s] for s in locus["copies"]),
                           masked=locus["masked_carriers"], markers=markers.get(key, []),
                           variants=variants, alignment=alignment, profiles=profile_rows,
                           alleles=[[a, sorted(indices), graph["sequences"][graph["alleles"][a]["sequence"]]]
                                    for a, indices in alleles.items()]))
    edges = {k: dict(ends=e["ends"], n_samples=e["n_samples"]) for k, e in graph["edges"].items()}
    write_html(dict(schema=graph["schema"], samples=graph["samples"], loci=loci, edges=edges,
                    folder=folder.name, embedded=embedded, layout=layout, maf=maf, paths=[], sequences={}, unresolved=unresolved,
                    unplacedCount=len(graph["unplaced"])), output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cohort", action="store_true", help="Use an existing run with graph/ and analysis/")
    args = parser.parse_args()
    if args.cohort:
        with (args.dataset / "graph" / "graph.json").open(encoding="utf8") as stream:
            render_cohort(json.load(stream), args.output, args.dataset)
    else:
        render(args.dataset, args.output)
