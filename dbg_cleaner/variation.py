"""Filter alignment columns without reloading assemblies or changing graph calls."""
import argparse
from collections import Counter
from contextlib import ExitStack
import csv
import hashlib
from itertools import product
import json
from pathlib import Path

from .graph import identifier

# Standard internal codon translation for descriptive counts only.
CODONS = dict(zip(map("".join, product("TCAG", repeat=3)),
                  "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))


def protein(row):
    dna = row.replace("-", "")
    return "".join(CODONS[dna[i:i+3]] for i in range(0, len(dna), 3))


def thresholds(parser):
    parser.add_argument("--maf", type=float, default=0.05, help="Minimum within-carrier MAF (default 0.05)")
    parser.add_argument("--min-call-rate", type=float, default=1.0,
                        help="Minimum fraction of callable carriers with a base (default 1)")


def validate(maf, rate):
    if not 0 <= maf <= 0.5 or not 0 < rate <= 1:
        raise ValueError("Expected 0 <= MAF <= 0.5 and 0 < minimum call rate <= 1")


def allele_profiles(item, columns, masks, samples, maf, emit):
    """Build complete SNP signatures before any frequency selection."""
    if not columns:
        return 0, []
    key = item["locus"]
    members, sources = {}, {}
    complete = 0
    for aid, row, bits in zip(item["ids"], item["rows"], masks):
        bases = "".join(row[j] for j in columns)
        if "-" in bases:
            continue
        complete |= bits
        members[bases] = members.get(bases, 0) | bits
        sources.setdefault(bases, []).append(aid)
    n = complete.bit_count()
    grid = identifier("G", key, columns)
    frequencies = []
    for bases, bits in sorted(members.items()):
        pid = identifier("H", grid, bases)
        count = bits.bit_count()
        minor = min(count, n - count) / n
        frequencies.append(minor)
        reason = "constant" if not minor else "low_maf" if minor < maf else "retained"
        emit["profile_sources"]([pid, key, bases, count, n, count/n, minor, reason,
                                  ",".join(sources[bases])])
        if reason == "retained":
            for name, calls in (("profiles", bits), ("profile_masks", complete)):
                emit[name]([pid, *format(calls, f"0{len(samples)}b")[::-1]])
    return n, frequencies


def analyse(item, samples, maf, rate, emit):
    key = item["locus"]
    rows, groups = item["rows"], item["members"]
    masks = [sum(1 << i for i in group) for group in groups]
    total = sum(map(len, groups))
    patterns, sites, eligible, kept, columns = {}, [], [], [], []
    for pos, column in enumerate(zip(*rows) if len(rows) > 1 else (), 1):
        states = set(column)
        if len(states) <= 1:
            continue
        codes = Counter()
        for base, group in zip(column, groups):
            if base != "-":
                codes[base] += len(group)
        n = sum(codes.values())
        freq = min(codes.values()) / n if len(codes) == 2 else None
        call_rate = n / total
        # Multiallelic substitutions also distinguish profiles. Only biallelic
        # columns can produce an individual binary SNP pattern.
        profile_column = len(codes) >= 2 and call_rate >= rate
        if profile_column:
            columns.append(pos - 1)
        state, pid = "", ""
        if len(codes) < 2:
            reason = "gap_only"
        elif len(codes) > 2:
            reason = "multiallelic"
        elif call_rate < rate:
            reason = "low_call_rate"
        else:
            state = min(codes, key=lambda b: (codes[b], b))
            mask = sum(m for b, m in zip(column, masks) if b != "-")
            yes = sum(m for b, m in zip(column, masks) if b == state)
            eligible.append((freq, (mask, yes), pos - 1))
            reason = "low_maf" if freq < maf else "retained"
            if reason == "retained":
                kept.append(pos - 1)
                pair = mask, yes
                if pair not in patterns:
                    patterns[pair] = identifier("P", key, hex(mask), hex(yes))
                pid = patterns[pair]
                emit["pattern_sources"]([pid, key, pos, state, ",".join(
                    aid for aid, b in zip(item["ids"], column) if b == state)])
        counts = " ".join(f"{b}:{codes[b]}" for b in sorted(codes))
        emit["variants"]([key, pos, counts, total-n, n, call_rate, freq, state, reason, pid,
                          int(profile_column)])
        sites.append([pos, counts, freq, reason, pid, total-n])
    for (mask, yes), pid in patterns.items():
        for name, bits in (("patterns", yes), ("pattern_masks", mask)):
            emit[name]([pid, *format(bits, f"0{len(samples)}b")[::-1]])
    complete, frequencies = allele_profiles(item, columns, masks, samples, maf, emit)

    def retained(threshold):
        return sum(f > 0 and f >= threshold for f in frequencies)

    for threshold in sorted({0, .01, .02, .05, .10, maf}):
        active = [(pair, j) for f, pair, j in eligible if f >= threshold]
        emit["sensitivity"]([key, threshold, len(active), len({pair for pair, j in active}),
                             len(frequencies), retained(threshold)])
    emit["locus_summary"]([key, item["family"], item["carriers"], total, item["original"],
                           len(rows), len({protein(row) for row in rows}),
                           sum(len(g)/total >= maf for g in groups), len(sites), len(kept), len(patterns),
                           len(columns), complete, len(frequencies), retained(maf)])
    return sites, len(patterns), len(frequencies), retained(maf)


def filter_cache(folder, out, maf=.05, min_call_rate=1.0):
    validate(maf, min_call_rate)
    meta = json.loads((folder / "metadata.json").read_text(encoding="utf8"))
    samples = meta["samples"]
    out.mkdir(parents=True)
    index = folder / "alignment_index.tsv"
    counts = Counter(loci=0, variable_columns=0, retained_sites=0, patterns=0,
                     observed_profiles=0, retained_profiles=0)
    with ExitStack() as stack:
        def writer(name, header):
            stream = stack.enter_context((out / (name + ".tsv")).open("x", encoding="utf8", newline=""))
            put = csv.writer(stream, delimiter="\t", lineterminator="\n").writerow
            put(header)
            return put

        emit = {
            "variants": writer("variants", "locus column counts gaps callable call_rate maf positive reason pattern profile_column".split()),
            "profiles": writer("profiles", ["id", *samples]),
            "profile_masks": writer("profile_masks", ["id", *samples]),
            "profile_sources": writer("profile_sources", "profile locus bases count callable frequency maf reason alleles".split()),
            "patterns": writer("patterns", ["id", *samples]),
            "pattern_masks": writer("pattern_masks", ["id", *samples]),
            "pattern_sources": writer("pattern_sources", "pattern locus column positive positive_alleles".split()),
            "locus_summary": writer("locus_summary", ("locus family carriers callable original_alleles callable_alleles "
                "translations frequent_alleles variable_columns retained_sites patterns "
                "profile_columns profile_callable observed_profiles retained_profiles").split()),
            "sensitivity": writer("sensitivity", "locus maf sites patterns observed_profiles retained_profiles".split()),
        }
        stream = stack.enter_context(index.open(encoding="utf8", newline=""))
        for row in csv.DictReader(stream, delimiter="\t"):
            key = row["locus"]
            if not key.isalnum():
                raise ValueError("Invalid locus identifier")
            content = (folder / (key + ".json")).read_bytes()
            if hashlib.sha256(content).hexdigest() != row["sha256"]:
                raise ValueError(f"Changed alignment cache for {key}")
            item = json.loads(content)
            sites, size, observed, retained = analyse(item, samples, maf, min_call_rate, emit)
            counts.update(loci=1, variable_columns=len(sites), patterns=size,
                          observed_profiles=observed, retained_profiles=retained,
                          retained_sites=sum(s[3] == "retained" for s in sites))
    settings = dict(maf=maf, min_call_rate=min_call_rate, counts=counts,
                    profile_definition="all_callable_snp_columns_before_maf_v1",
                    index_sha256=hashlib.sha256(index.read_bytes()).hexdigest(), **meta)
    (out / "settings.json").write_text(json.dumps(settings, indent=2), encoding="utf8")
    return dict(counts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Existing alignments directory")
    parser.add_argument("out", type=Path, help="New analysis directory")
    thresholds(parser)
    try:
        print(json.dumps(filter_cache(**vars(parser.parse_args())), indent=2))
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
