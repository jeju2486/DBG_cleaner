"""Diagnose an existing DBG cleaner graph without rebuilding it or editing its files."""
import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path


def records(stream, *, locus_ids=False):
    """Stream the original indent=2 graph export one locus, path or unplaced record at a time."""
    section = None
    for line in stream:
        if line.startswith('  "'):
            section = line.split('"')[1]
        if section == "anchoring" and line.startswith(('    "initial": [', '    "retained": [')):
            name = line.split('"')[1]
            if not line.rstrip().endswith("[]"):
                for value in stream:
                    if value.startswith("    ]"):
                        break
                    yield name, json.loads(value.rstrip().rstrip(","))
        if section == "loci" and line.startswith('    "L') and line.rstrip().endswith(": {"):
            block = ["{"]
        elif section in {"paths", "unplaced"} and line.rstrip() == "    {":
            block = [line]
        else:
            continue
        for part in stream:
            if part.rstrip() in ("    }", "    },"):
                block.append("}")
                break
            block.append(part)
        record = json.loads("".join(block))
        if locus_ids and section == "loci":
            record["locus"] = line.split('"')[1]
        yield section, record


def reason(g, path, method):
    flags = g["flags"]
    if not g["family"]:
        if not g["families"]:
            return "membership", "no_family"
        blockers = {"conflicting_ids", "split_or_duplicate_id", "contig_disagreement",
                    "unknown_strand", "nonunique_membership"}
        return "membership", "+".join(sorted(blockers.intersection(flags))) or "other"
    if method == "external":
        return "position", "external_label_missing"
    if "competing_copies" in flags:
        return "position", "competing_copies"
    if "consensus_status" in g:
        if path["unplaced"]:
            return "position", "consensus_context_blocked_by_unplaced"
        return "position", "consensus_" + g["consensus_status"]
    if method == "junction":
        if g.get("junction"):
            return "position", "junction_not_accepted"
        if path["unplaced"]:
            return "position", "junction_context_blocked_by_unplaced"
        return "position", "no_bracketing_anchor_pair"
    if not method:
        return "position", "repeat_no_seed_locus"
    if method != "oriented_flanks":
        return "position", "unexpected_" + method
    if path["unplaced"]:
        return "position", "repeat_context_blocked_by_unplaced"
    if not any(g["context"]):
        return "position", "repeat_no_usable_flank"
    return "position", "repeat_unmatched_or_ambiguous_flanks"


def diagnose(run, out):
    root = run / "graph" if (run / "graph").is_dir() else run
    summary = json.loads((root / "summary.json").read_text(encoding="utf8"))
    out.mkdir(parents=True, exist_ok=False)
    methods, anchors = {}, set()
    reasons, stages, flags, unplaced, counts = (Counter() for _ in range(5))
    families, samples = defaultdict(Counter), defaultdict(Counter)
    examples = []
    example_counts = Counter()
    with (root / "graph.json").open(encoding="utf8") as stream:
        for kind, item in records(stream):
            counts[kind] += 1
            if kind == "initial":
                anchors.add(item)
            elif kind == "retained":
                anchors.discard(item)
            elif kind == "loci":
                methods[item["family"]] = item["method"]
            elif kind == "unplaced":
                unplaced[item["reason"]] += 1
                if not item["evidence"]:
                    counts["unplaced_without_contig_evidence"] += 1
            elif kind == "paths":
                sample = samples[item["sample"]]
                sample["paths"] += 1
                sample["blocked_paths"] += bool(item["unplaced"])
                for g in item["occurrences"]:
                    counts["occurrences"] += 1
                    if g["kind"] != "CDS":
                        continue
                    sample["cds"] += 1
                    counts["cds"] += 1
                    family = g["family"]
                    method = methods.get(family, "junction" if family in anchors else "")
                    group = families[family or "(no assigned family)"]
                    group["cds"] += 1
                    if item["unplaced"]:
                        counts["cds_on_blocked_paths"] += 1
                    if g["locus"]:
                        continue
                    stage, cause = reason(g, item, method)
                    stages[stage] += 1
                    reasons[cause] += 1
                    flags.update(g["flags"])
                    for row in (sample, group):
                        row["unresolved"] += 1
                        row[stage] += 1
                        row["on_blocked_paths"] += bool(item["unplaced"])
                    group["reason_" + cause] += 1
                    if stage == "position":
                        counts["position_on_blocked_paths"] += bool(item["unplaced"])
                        counts["position_without_flanks"] += not any(g["context"])
                        counts["position_without_candidates"] += not g["candidates"]
                    if example_counts[cause] < 5:
                        example_counts[cause] += 1
                        examples.append([cause, item["sample"], item["contig"], g["feature"],
                                         g["id"], family, ",".join(g["families"]), method,
                                         ",".join(g["flags"]), len(g["candidates"]),
                                         len(item["unplaced"]), json.dumps(g["context"])])
    for key in ("paths", "loci", "occurrences", "unplaced", "initial_anchors", "retained_anchors"):
        if counts[key.removesuffix("_anchors")] != summary[key]:
            raise ValueError(f"{key} disagrees with summary. Use the original graph export.")
    if sum(reasons.values()) != summary["unresolved_cds"] or len(samples) != summary["samples"]:
        raise ValueError("Unresolved or sample count disagrees with summary.")
    counts["samples_all_paths_blocked"] = sum(r["blocked_paths"] == r["paths"] for r in samples.values())
    counts["unresolved_cds"] = sum(reasons.values())

    def table(name, header, rows):
        with (out / (name + ".tsv")).open("x", encoding="utf8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)

    for label, data in (("sample", samples), ("family", families)):
        cols = ["cds", "unresolved", "membership", "position", "on_blocked_paths"]
        if label == "sample":
            cols += ["paths", "blocked_paths"]
        else:
            cols += sorted(k for k in set().union(*data.values()) if k.startswith("reason_"))
        table(label, [label, *cols], ([k, *(v[c] for c in cols)] for k, v in
                                      sorted(data.items(), key=lambda x: -x[1]["unresolved"])))
    table("examples", "reason sample contig feature occurrence family candidate_families method flags candidates unplaced_tokens context".split(), examples)
    report = dict(counts=counts, unresolved_by_stage=stages,
                  unresolved_by_reason=dict(reasons.most_common()), overlapping_flags=flags,
                  separate_unplaced_records=unplaced)
    result = json.dumps(report, indent=2)
    (out / "diagnosis.json").write_text(result + "\n", encoding="utf8")
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--out", type=Path, help="Fresh directory (default RUN/diagnosis)")
    args = parser.parse_args()
    try:
        diagnose(args.run, args.out or args.run / "diagnosis")
    except (ValueError, OSError, KeyError) as error:
        parser.error(str(error))
