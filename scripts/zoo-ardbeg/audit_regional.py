"""Read-only audit. Run with the DBG cleaner environment. Prints JSON to stdout."""
import argparse
import json
import statistics as st
from collections import Counter, defaultdict
from itertools import combinations
from math import sqrt
from pathlib import Path

from dbg_cleaner.carriage import associations, matrix, records, rows
from dbg_cleaner.rerun import digest

cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("run", type=Path)
cli.add_argument("--metadata", type=Path, help="TSV: sample, optional lineage and numeric QC fields")
a = cli.parse_args()
g, c = a.run/"graph", a.run/"carriage"
summary = json.loads((c/"summary.json").read_text())
screen = summary["carriage_sensitivity"]
samples = json.loads((a.run/"analysis/settings.json").read_text())["samples"]
for path, key in [(g/"carriage.tsv", "carriage_sha256"), (c/"carriage_callable.tsv", "mask_sha256")]:
    if digest(path) != screen[key]:
        raise ValueError(f"Mixed inputs at {path}")
calls = matrix(g/"carriage.tsv", samples)
masks = matrix(c/"carriage_callable.tsv", samples)
regions = {r["locus"]: r for r in rows(g/"locus_regions.tsv")}
if not calls.keys() == masks.keys() == regions.keys() or any(
        r["map_id"] != summary["map_id"] for r in regions.values()):
    raise ValueError("Loci or maps differ")
data = {s: Counter() for s in samples}
lengths = defaultdict(list)
seen, repeated, placed, several = (Counter() for _ in range(4))
flags = Counter()
bits = {s: 1 << j for j,s in enumerate(samples)}
with (g/"graph.json").open(encoding="utf8") as stream:
    for kind,p in records(stream):
        if kind != "paths":
            continue
        s = p["sample"]
        bit = bits[s]
        lengths[s].append(p["length"])
        for gene in p["occurrences"]:
            if gene["kind"] != "CDS":
                continue
            f = gene.get("family")
            if not f:
                flags.update(gene["flags"] or ["unlabelled"])
                continue
            repeated[f] |= seen[f] & bit
            seen[f] |= bit
            data[s]["assigned_cds" if gene["locus"] else "unresolved_cds"] += 1
eligible = []
for k,y in calls.items():
    f, m = regions[k]["family"], masks[k]
    if y & ~m or y & ~seen[f]:
        raise ValueError(f"Invalid positive mask {k}")
    several[f] |= placed[f] & y
    placed[f] |= y
    if min(y.bit_count(), (m ^ y).bit_count()) >= 40 and min(
            y.bit_count(), (m ^ y).bit_count()) >= screen["maf"] * m.bit_count():
        eligible.append(k)
agg = Counter()
for f,d in seen.items():
    missing = d & ~placed[f]
    agg["detected"] += d.bit_count()
    agg["detected_without_any_placement"] += missing.bit_count()
    agg["one_observed_CDS_without_placement"] += (missing & ~repeated[f]).bit_count()
    agg["multiple_observed_CDS"] += repeated[f].bit_count()
    agg["multiple_distinct_loci_in_same_isolate"] += several[f].bit_count()
agg["families_with_simultaneous_loci"] = sum(bool(v) for v in several.values())
if agg["detected"] != summary["totals"]["detected_families"]:
    raise ValueError("Graph and detection summary differ")
meta = {}
if a.metadata:
    for row in rows(a.metadata):
        if row["sample"] in meta:
            raise ValueError("Duplicate metadata sample")
        meta[row["sample"]] = row
metrics = {}
for s,bit in bits.items():
    sizes = sorted(lengths[s], reverse=True)
    half = sum(sizes)/2
    for n50 in sizes:
        half -= n50
        if half <= 0:
            break
    metrics[s] = dict(meta.get(s, {}), graph_paths=len(sizes), graph_N50=n50)
    data[s]["unknown_rate"] = sum(not (m & bit) for m in masks.values())/len(masks)
    data[s]["unresolved_rate"] = data[s]["unresolved_cds"]/max(1, data[s]["assigned_cds"]+data[s]["unresolved_cds"])
fields = {"graph_paths","graph_N50"} | (set(next(iter(meta.values()))) if meta else set())
metrics = {s:{k:r.get(k,"NA") for k in sorted(fields)} for s,r in metrics.items()}
burden = {k:{s:d[k] for s,d in data.items()} for k in ("unknown_rate","unresolved_rate")}
qc = list(associations(metrics, burden))
groups = defaultdict(list)
for s in samples:
    groups[metrics[s].get("lineage","NA")].append(data[s]["unknown_rate"])
pairs, phi = defaultdict(Counter), defaultdict(list)
N = len(samples)
for x,y in combinations(eligible,2):
    same = regions[x]["region"] == regions[y]["region"]
    label = "same_interval" if same else "different_intervals"
    u,v = masks[x],masks[y]
    nu,nv,both = u.bit_count(),v.bit_count(),(u&v).bit_count()
    denom = sqrt(nu*(N-nu)*nv*(N-nv))
    if denom:
        phi[label].append((N*both-nu*nv)/denom)
    p,q = calls[x]&v,calls[y]&u
    cells = [(p&q).bit_count(),(p&~q).bit_count(),(q&~p).bit_count(),both-(p|q).bit_count()]
    pairs[label]["pairs"] += 1
    pairs[label]["joint_n_below_80"] += int(both<80)
    pairs[label]["all_cells_ge_20"] += int(min(cells)>=20)
for label,vals in phi.items():
    pairs[label].update({"nonconstant_mask_pairs":len(vals)})
    pairs[label]["median_mask_phi"] = st.median(vals)
print(json.dumps(dict(map_id=summary["map_id"],observed_family_isolate_counts=agg,
    no_family_flags_nonexclusive=flags,metadata_matches=len(set(samples)&meta.keys()),
    spearman=qc,lineage_unknown={k:[len(v),st.median(v)] for k,v in groups.items()},
    supported_loci=len(eligible),carriage_pairs_before_distance=pairs),indent=2))
