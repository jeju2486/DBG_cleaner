"""Read an existing DBG cleaner run and KOVAR calculation summary. No writes."""
import argparse
import csv
import json
from pathlib import Path


def rows(path):
    with path.open(encoding="utf8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def compare(run, summary):
    folder = run / "analysis"
    config = json.loads((folder / "settings.json").read_text(encoding="utf8"))
    n = len(config["samples"])
    maf = config["maf"]
    counts = config["counts"]
    frequent = sum(int(r["frequent_alleles"]) for r in rows(folder / "locus_summary.tsv"))
    profiles = sum(int(r["observed_profiles"]) for r in rows(folder / "sensitivity.tsv")
                   if float(r["maf"]) == maf)
    print(f"DBG cleaner: {n:,} samples, MAF >= {maf:g}")
    print(f"Exact alleles with carrier frequency >= {maf:g}: {frequent:,} (descriptive only)")
    print(f"Observed profiles summed over loci: {profiles:,}")
    if "retained_profiles" in counts:
        print(f"Independently retained profiles: {counts['retained_profiles']:,}")
    print(f"Retained sites: {counts['retained_sites']:,}")
    print(f"Within-locus patterns: {counts['patterns']:,}")

    # KOVAR groups identical vectors globally, including the missing-call mask.
    # Keep orientation fixed and show both counts without changing either input.
    unique = set()
    with (folder / "patterns.tsv").open() as calls, (folder / "pattern_masks.tsv").open() as masks:
        header = ["id", *config["samples"]]
        for stream in (calls, masks):
            if next(csv.reader(stream, delimiter="\t")) != header:
                raise ValueError("Inconsistent sample order")
        for call, mask in zip(calls, masks, strict=True):
            key, values = call.rstrip().split("\t", 1)
            other, valid = mask.rstrip().split("\t", 1)
            if key != other:
                raise ValueError("Pattern and mask IDs differ")
            unique.add((values, valid))
    print(f"Globally distinct DBG call and mask pairs: {len(unique):,}")
    original = json.loads(summary.read_text(encoding="utf8"))
    baseline = original["patterns"]
    print(f"KOVAR: {original['samples']:,} samples, {baseline:,} patterns")
    if original["samples"] != n:
        raise ValueError("Sample counts differ. Check cohort selection.")
    if baseline:
        for label, size in (("Within-locus", counts["patterns"]), ("Global", len(unique))):
            print(f"{label} DBG minus KOVAR: {size-baseline:+,} ({(size-baseline)/baseline:+.1%})")
    print("Counts only. Matching sample counts do not establish identical cohorts or feature coverage.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="DBG cleaner run directory")
    parser.add_argument("summary", type=Path, help="KOVAR calculation_summary.json")
    args = parser.parse_args()
    try:
        compare(args.run, args.summary)
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))
