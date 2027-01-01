"""Read-only DBG diagnostic. Run from a source checkout with Python >=3.10."""
import argparse
import csv
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from dbg_cleaner.carriage import audit, matrix, rows, save
from audit_profiles import compare, examples
from audit_breaks import trials

csv.field_size_limit(64 << 20)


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
    result, samples, calls = audit(run, out, args.metrics, args.labels, args.kovar_maf)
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
