"""Read-only DBG diagnostic. Run from a source checkout with Python >=3.10."""
import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
import statistics
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from diagnose_unresolved import records
from audit_profiles import compare, examples
from audit_breaks import trials

csv.field_size_limit(64 << 20)


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def save(path, data):
    with path.open("x", encoding="utf8", newline="") as f:
        writer = None
        for row in data:
            if writer is None:
                writer = csv.DictWriter(f, list(row), delimiter="\t", lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)


def matrix(path, samples):
    values = {}
    with path.open(encoding="utf8") as stream:
        if next(stream).rstrip().split("\t") != ["id", *samples]:
            raise ValueError(f"Sample order mismatch in {path}")
        for line in stream:
            key, data = line.rstrip("\n").split("\t", 1)
            bits = data.replace("\t", "")
            if key in values or len(bits) != len(samples) or set(bits) - set("01"):
                raise ValueError(f"Invalid matrix row {key}")
            values[key] = int(bits[::-1], 2)
    return values


def rank(values):
    counts = Counter(values)
    ranks = {}
    start = 0
    for v in sorted(counts):
        ranks[v] = start + counts[v] / 2
        start += counts[v]
    return [ranks[v] for v in values]


def associations(metrics, burdens):
    groups = defaultdict(list)
    for s, row in metrics.items():
        groups["pooled"].append(s)
        if row.get("lineage") not in (None, "", "NA", "."):
            groups["lineage=" + row["lineage"]].append(s)
    for group, ids in groups.items():
        for field in sorted(set(metrics[ids[0]]) - {"lineage", "sample"}):
            keep = [s for s in ids if metrics[s][field] not in ("", "NA", ".")
                    and math.isfinite(float(metrics[s][field]))]
            x = rank([float(metrics[s][field]) for s in keep])
            for name, values in burdens.items():
                y = rank([values[s] for s in keep])
                rho = statistics.correlation(x, y) if len(x) >= 3 and min(len(set(x)), len(set(y))) > 1 else "NA"
                yield dict(group=group, metric=field, burden=name, n=len(x), spearman=rho)


def projection(run, samples, parents):
    html = run/"overview.html"
    if not html.exists():
        return {}, None, None
    data = html.read_text(encoding="utf8").partition("const graph=")[2]
    if not data:
        return {}, None, None
    g = json.JSONDecoder().raw_decode(data.lstrip())[0]
    if g["samples"] != samples or {k: v["family"] for k, v in g["loci"].items()} != parents:
        raise ValueError("Preview and graph disagree")
    ref = g.get("reference")
    method = {}
    if ref:
        method = dict.fromkeys(parents, "unmapped")
        method.update(dict.fromkeys(ref["ambiguous"], "ambiguous"))
        method.update({k: v["method"] for k, v in ref["positions"].items()})
    return method, set(g["ambiguous"]) if "ambiguous" in g else None, ref and ref["name"]


FIELDS = "assigned_copies carriers masked_carriers callable edge_cds blocked_cds one_flank competing".split()
EXTRA = "unresolved_family_cds ambiguous_or_missing_family_cds unplaced paths blocked_paths".split()


def audit(run, out, metrics_file, labels):
    folder = run/"graph"
    with (folder/"carriage.tsv").open() as f:
        samples = next(f).rstrip().split("\t")[1:]
    bits = {s: 1 << i for i, s in enumerate(samples)}
    if not samples or len(bits) != len(samples):
        raise ValueError("Expected unique samples")
    carriage = matrix(folder/"carriage.tsv", samples)
    calls = matrix(folder/"allele_callable.tsv", samples)
    sample = {s: Counter() for s in samples}
    locus, parents, methods = {}, {}, {}
    family = defaultdict(Counter)
    detected, unresolved, uncertain = Counter(), Counter(), Counter()
    with (folder/"graph.json").open(encoding="utf8") as f:
        for kind, obj in records(f, locus_ids=True):
            if kind == "loci":
                k, fam = obj["locus"], obj["family"]
                parents[k], methods[k] = fam, obj["method"]
                locus[k] = Counter()
                masked = set(obj["masked_carriers"])
                present = resolved = 0
                for s, n in obj["copies"].items():
                    present |= bits[s]
                    ok = n == 1 and s not in masked
                    if ok:
                        resolved |= bits[s]
                    for c in (sample[s], locus[k]):
                        c.update(carriers=1, masked_carriers=int(s in masked), callable=int(ok))
                if (present, resolved) != (carriage[k], calls[k]):
                    raise ValueError(f"Graph/matrix mismatch at {k}")
                family[fam]["loci"] += 1
                family[fam]["expected_copies"] += sum(obj["copies"].values())
            elif kind == "unplaced":
                s = obj["sample"]
                sample[s]["unplaced"] += 1
                for fam in obj["families"]:
                    family[fam]["unplaced"] += 1
                    uncertain[fam] |= bits[s]
            elif kind == "paths":
                s = obj["sample"]
                blocked = bool(obj["unplaced"])
                sample[s].update(paths=1, blocked_paths=int(blocked))
                genes = [g for g in obj["occurrences"] if g["kind"] == "CDS"]
                for i, g in enumerate(genes):
                    k, fam = g["locus"], g["family"]
                    flags = g["flags"]
                    counts = dict(assigned_copies=int(bool(k)), blocked_cds=int(blocked),
                                  edge_cds=int(not obj["circular"] and i in (0, len(genes)-1)),
                                  one_flank=int("one_flank_match" in flags),
                                  competing=int("competing_copies" in flags or
                                                g.get("consensus_status") == "competing_copies"))
                    sample[s].update(counts)
                    if fam:
                        detected[fam] |= bits[s]
                        family[fam].update(counts)
                        if k:
                            if parents[k] != fam:
                                raise ValueError(k)
                            locus[k].update(counts)
                        else:
                            unresolved[fam] |= bits[s]
                            uncertain[fam] |= bits[s]
                            family[fam]["unresolved_family_cds"] += 1
                            sample[s]["unresolved_family_cds"] += 1
                    else:
                        sample[s]["ambiguous_or_missing_family_cds"] += 1
                        for candidate in g["families"]:
                            uncertain[candidate] |= bits[s]
                            family[candidate]["candidate_cds"] += 1
    if not parents or parents.keys() != calls.keys() or parents.keys() != carriage.keys():
        raise ValueError("Incomplete graph or unsupported graph encoding")
    if any(c["expected_copies"] != c["assigned_copies"] for c in family.values()):
        raise ValueError("Occurrence totals disagree with graph copies")
    method, conflicts, reference = projection(run, samples, parents)
    for fam in family:
        for s, bit in bits.items():
            sample[s]["detected_families"] += bool(detected[fam] & bit)
            sample[s]["families_with_unresolved"] += bool(unresolved[fam] & bit)
    for k, fam in parents.items():
        risk = uncertain[fam] & ~carriage[k]
        locus[k]["uncertain_zeros"] = risk.bit_count()
        for s, bit in bits.items():
            if risk & bit:
                sample[s]["uncertain_zeros"] += 1
            if conflicts is not None and k in conflicts and carriage[k] & bit:
                sample[s]["conflicting_context_carriers"] += 1
    fields = FIELDS + EXTRA + ["detected_families", "families_with_unresolved", "uncertain_zeros"]
    save(out/"samples.tsv", (dict(sample=s, **{f: c[f] for f in fields},
        conflicting_context_carriers=c["conflicting_context_carriers"] if conflicts is not None else "NA")
        for s, c in sample.items()))
    save(out/"families.tsv", (dict(family=f, detected_samples=detected[f].bit_count(),
        unresolved_samples=unresolved[f].bit_count(), **{a: c[a] for a in
        "loci assigned_copies unresolved_family_cds candidate_cds unplaced edge_cds blocked_cds one_flank competing".split()})
        for f, c in family.items()))
    save(out/"loci.tsv", (dict(locus=k, family=f, assignment=methods[k],
        **{a: locus[k][a] for a in FIELDS + ["uncertain_zeros"]},
        family_unresolved_cds=family[f]["unresolved_family_cds"], family_unplaced=family[f]["unplaced"],
        reference=method.get(k, "NA"), conflicting_context=int(k in conflicts) if conflicts is not None else "NA",
        known_mobility="NA") for k, f in parents.items()))
    # A review flag, never a replacement for the production carriage matrix.
    save(out/"review.tsv", (dict(locus=k, family=f,
        uncertain_zero_samples=json.dumps([s for s,b in bits.items() if b & uncertain[f] & ~carriage[k]]),
        masked_carrier_samples=json.dumps([s for s,b in bits.items() if b & carriage[k] & ~calls[k]]))
        for k,f in parents.items()))
    metrics = {}
    if metrics_file:
        for row in rows(metrics_file):
            s = row["sample"]
            if s in metrics:
                raise ValueError(f"Duplicate sample {s}")
            if s in sample:
                metrics[s] = row
        if not metrics:
            raise ValueError("No matching metrics")
        save(out/"controls.tsv", associations(metrics, {f: {s: c[f] for s,c in sample.items()} for f in fields}))
    if labels:
        groups = defaultdict(set)
        for row in rows(labels):
            if row["locus"] not in parents:
                raise ValueError(row["locus"])
            groups[row["stratum"]].add(row["locus"])
        burdens = {name: {s: sum(bool(carriage[k] & b) for k in keys) for s,b in bits.items()}
                   for name, keys in groups.items()}
        save(out/"secondary.tsv", (dict(stratum=name, loci=len(groups[name]), sample=s, carriers=n)
            for name, values in burdens.items() for s,n in values.items()))
        if metrics:
            save(out/"secondary_controls.tsv", associations(metrics, burdens))
    unavailable = ["independent mobility evidence", "paired upstream processing", "isolate pair distances"]
    if not method:
        unavailable.append("reference projection")
    if conflicts is None:
        unavailable.append("layout context conflicts")
    if not metrics:
        unavailable.append("independent assembly metrics")
    if not any(r.get("lineage") not in (None, "", ".", "NA") for r in metrics.values()):
        unavailable.append("within-lineage controls")
    return dict(samples=len(samples), loci=len(locus), families=len(family), reference=reference,
                unavailable_or_not_assessed=unavailable,
                projection=Counter(method.values()) or None, conflicting_loci=None if conflicts is None else len(conflicts),
                metrics_matched=len(metrics), totals={f: sum(c[f] for c in sample.values()) for f in fields}), samples, calls


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("run", "out", "--metrics", "--labels", "--kovar-profiles"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--kovar-maf", type=float)
    args = parser.parse_args()
    run, out = args.run.resolve(), args.out.resolve()
    if out.is_relative_to(run) or not (run/"graph/graph.json").is_file():
        parser.error("Use a completed DBG run and a new directory outside it")
    out.mkdir(parents=True, exist_ok=False)
    result, samples, calls = audit(run, out, args.metrics, args.labels)
    repeats, summary = trials()
    save(out/"breaks.tsv", repeats)
    result["synthetic_breaks"] = summary
    result["synthetic_profiles"] = examples()
    result["profiles"] = compare(run, samples, calls, save, rows, matrix, out, args)
    report = json.dumps(result, indent=2)
    (out/"summary.json").write_text(report + "\n", encoding="utf8")
    print(report)


if __name__ == "__main__":
    main()
