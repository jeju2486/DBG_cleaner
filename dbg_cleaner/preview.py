"""Render a portable, offline inspection page for a small graph."""
import argparse
import csv
import json
from collections import defaultdict
from itertools import groupby
from pathlib import Path


def write_html(graph, output):
    if graph["schema"] != "dbg-cleaner-1":
        raise ValueError("Unsupported graph schema")
    template = Path(__file__).with_name("viewer.html").read_text(encoding="utf8")
    payload = json.dumps(graph, separators=(",", ":")).replace("<", r"\u003c")
    with output.open("x", encoding="utf8") as stream:
        stream.write(template.replace("/*GRAPH_DATA*/", payload))


def render(dataset, output):
    write_html(json.loads((dataset / "graph.json").read_text(encoding="utf8")), output)


def render_cohort(graph, output, analysis_root=None):
    """Write a compact offline index and load paths and allele details on demand."""
    folder = output.with_name(output.stem + "_data")
    folder.mkdir()

    def part(name, data):
        with (folder / (name + ".js")).open("x", encoding="utf8") as stream:
            stream.write("receivePart(" + json.dumps(name) + ",")
            json.dump(data, stream, separators=(",", ":"))
            stream.write(");\n")

    order = {}
    carriers = defaultdict(lambda: defaultdict(set))
    markers = defaultdict(list)
    unresolved = 0
    for marker in graph["markers"].values():
        markers[marker["locus"]].append(marker)
    for i, (sample, paths) in enumerate(groupby(graph["paths"], lambda p: p["sample"])):
        assert graph["samples"][i] == sample
        rows, gaps = [], {}
        for p in paths:
            genes = []
            for g in p["occurrences"]:
                key = g["locus"]
                if key:
                    order[key] = None
                    if g["allele"]:
                        carriers[key][g["allele"]].add(i)
                elif g["kind"] == "CDS":
                    unresolved += 1
                genes.append({k: g[k] for k in ("feature", "start", "end", "strand", "flags",
                                               "locus", "family", "allele", "kind")})
            for step in p["steps"]:
                if step["sequence"]:
                    gaps[step["sequence"]] = graph["sequences"][step["sequence"]]
            rows.append(dict(sample=sample, contig=p["contig"], circular=p["circular"],
                             occurrences=genes, steps=p["steps"]))
        part(f"s{i}", dict(paths=rows, sequences=gaps))

    loci = {}
    sites = defaultdict(list)
    maf = None
    if analysis_root:
        analysis = analysis_root / "analysis"
        maf = json.loads((analysis / "settings.json").read_text(encoding="utf8"))["maf"]
        with (analysis / "variants.tsv").open(encoding="utf8", newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                sites[row["locus"]].append([int(row["column"]), row["counts"], row["maf"],
                                            row["reason"], row["pattern"], int(row["gaps"])])
    for i, key in enumerate(order):
        locus = graph["loci"][key]
        alleles = carriers.pop(key, {})
        loci[key] = dict(family=locus["family"], method=locus["method"], count=len(locus["copies"]),
                         masked=len(locus["masked_carriers"]), diversity=len(alleles), part=f"l{i}")
        if len(order) <= 32:
            loci[key]["counts"] = [len(ids) for ids in alleles.values()]
        variants = sites.pop(key, [])
        loci[key]["patterns"] = len({s[4] for s in variants if s[4]})
        alignment = None
        if variants:
            alignment = json.loads((analysis_root / "alignments" / (key + ".json")).read_bytes())
        if len(order) <= 32:
            loci[key]["pattern_counts"] = list({s[4]: min(int(v.split(":")[1]) for v in s[1].split())
                                                  for s in variants if s[4]}.values())
        part(f"l{i}", dict(masked=locus["masked_carriers"], markers=markers.get(key, []),
                           variants=variants, alignment=alignment,
                           alleles=[[a, sorted(indices), graph["sequences"][graph["alleles"][a]["sequence"]]]
                                    for a, indices in alleles.items()]))
    edges = {k: dict(ends=e["ends"], n_samples=e["n_samples"]) for k, e in graph["edges"].items()}
    write_html(dict(schema=graph["schema"], samples=graph["samples"], loci=loci, edges=edges,
                    folder=folder.name, maf=maf, paths=[], sequences={}, unresolved=unresolved,
                    unplacedCount=len(graph["unplaced"])), output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    render(args.dataset, args.output)
