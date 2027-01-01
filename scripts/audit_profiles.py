"""Compare retained sample partitions without writing either production format."""
from collections import Counter, defaultdict
import hashlib
import json

from dbg_cleaner.variation import analyse, validate


def partition(item, columns, maf):
    groups = Counter()
    mask = 0
    if columns:
        for row, ids in zip(item["rows"], item["members"]):
            key = "".join(row[j] for j in columns)
            if "-" not in key:
                bits = sum(1 << i for i in ids)
                groups[key] |= bits
                mask |= bits
    n = mask.bit_count()
    kept = set()
    excluded = 0
    for bits in groups.values():
        minor = min(bits.bit_count(), n-bits.bit_count())
        if minor and minor / n >= maf:
            kept.add((mask, bits))
        elif minor:
            excluded += 1
    return mask, set(groups.values()), kept, excluded


def splits(a, b):
    return sum(sum(bool(x & y) for y in b) > 1 for x in a)


def measure(item, samples, maf, rate, second, stored=None, sources=None):
    emitted = defaultdict(list)
    emit = {k: emitted[k].append for k in ("patterns", "pattern_masks", "profiles", "profile_masks",
            "variants", "pattern_sources", "profile_sources", "sensitivity", "locus_summary")}
    analyse(item, samples, maf, rate, emit)
    if sources:
        for name, stream in sources.items():
            for record in emitted[name]:
                actual = next(stream, {})
                if list(actual.values()) != ["" if v is None else str(v) for v in record]:
                    raise ValueError(f"{name} disagrees with alignment at {item['locus']}")
    if stored is not None:
        for name, matrix in stored.items():
            for key, *data in emitted[name]:
                if matrix.pop(key, None) != int("".join(data)[::-1], 2):
                    raise ValueError(f"{name} diverges at {key}")
    cols = defaultdict(list)
    for v in emitted["variants"]:
        if v[-1]:
            cols[v[8]].append(v[1]-1)
    base, rare, multi = cols["retained"], cols["low_maf"], cols["multiallelic"]
    native = partition(item, base+rare+multi, maf)
    filtered = partition(item, base, second)
    nm, ng, nk, ne = native
    fm, fg, fk, fe = filtered
    if len(nk) != len(emitted["profiles"]):
        raise ValueError("Native signature reconstruction failed")
    stats = dict(native=len(nk), filtered=len(fk), identical=len(nk & fk),
                 native_only=len(nk-fk), filtered_only=len(fk-nk),
                 loci_with_both_grids=int(bool(base)), no_filtered_grid=int(bool(rare or multi) and not base),
                 changed_masks=int(bool(base) and nm != fm),
                 extra_callable_filtered=(fm & ~nm).bit_count(),
                 same_positive_changed_mask=len({b for _,b in nk} & {b for _,b in fk})-len(nk & fk),
                 splits_filtered_to_native=splits(fg,ng), merges_filtered_to_native=splits(ng,fg),
                 native_low_maf=ne, filtered_low_maf=fe, rare_columns=len(rare), multi_columns=len(multi),
                 rare_effect=int(bool(rare) and partition(item, base+multi, maf)[2] != nk),
                 multi_effect=int(bool(multi) and partition(item, base+rare, maf)[2] != nk))
    return stats, fk


def examples():
    result = {}
    for name, data in {
            "neutral_by_construction": [("GCT",49), ("GCC",49), ("GCA",2)],
            "rare_background": [("GCT",49), ("GCC",50), ("ACT",1)],
            "distinct_states": [("GCT",50), ("GAT",50)],
            "partial": [("GCTGCT",49), ("GCTGCC",49), ("ACTGCT",1), ("---GCT",1)]}.items():
        groups, n = [], 0
        for _, count in data:
            groups.append(list(range(n,n+count)))
            n += count
        item = dict(locus="test", family="test", original=len(data), carriers=n, members=groups,
                    rows=[r for r,_ in data], ids=[str(i) for i in range(len(data))])
        stats,_ = measure(item, list(range(n)), .05, .95 if name=="partial" else 1, .05)
        result[name] = {k:v for k,v in stats.items() if v}
    return result


def compare(run, samples, calls, save, rows, matrix, out, args):
    folder, cache = run/"analysis", run/"alignments"
    index = cache/"alignment_index.tsv"
    names = ("patterns", "pattern_masks", "profiles", "profile_masks")
    tables = ("variants", "profile_sources", "pattern_sources")
    required = [index, cache/"metadata.json", folder/"settings.json",
                *(folder/(n+".tsv") for n in names + tables)]
    missing = [str(p.relative_to(run)) for p in required if not p.exists()]
    if missing:
        return dict(unavailable=missing)
    settings = json.loads((folder/"settings.json").read_bytes())
    if (settings["samples"] != samples or json.loads((cache/"metadata.json").read_bytes())["samples"] != samples
            or hashlib.sha256(index.read_bytes()).hexdigest() != settings["index_sha256"]):
        raise ValueError("Sample order or alignment index mismatch")
    maf,rate = settings["maf"], settings["min_call_rate"]
    second = maf if args.kovar_maf is None else args.kovar_maf
    validate(second, rate)
    stored = {n: matrix(folder/(n+".tsv"), samples) for n in names}
    sources = {n: rows(folder/(n+".tsv")) for n in tables}
    expected = defaultdict(set)
    if args.kovar_profiles:
        order = args.kovar_profiles.with_suffix(".samples.txt")
        if order.read_text(encoding="utf8").splitlines() != samples:
            raise ValueError("KOVAR sample order mismatch")
        for r in rows(args.kovar_profiles):
            k = r["locus"]
            if k not in calls or k in expected and None in expected[k]:
                raise ValueError(k)
            if r["mask"] == r["calls"] == ".":
                if expected[k]:
                    raise ValueError(k)
                expected[k].add(None)
                continue
            if any(len(r[n]) != len(samples) or set(r[n])-set("01") for n in ("mask","calls")):
                raise ValueError(k)
            pair = tuple(int(r[n][::-1], 2) for n in ("mask","calls"))
            if pair in expected[k] or pair[1] & ~pair[0]:
                raise ValueError(k)
            expected[k].add(pair)
        if expected.keys() != calls.keys():
            raise ValueError("Require all loci including empty KOVAR profile sets")
    report, totals, seen = [], Counter(), set()
    for r in rows(index):
        k = r["locus"]
        if not k.isalnum() or k in seen:
            raise ValueError(k)
        seen.add(k)
        raw = (cache/(k+".json")).read_bytes()
        if hashlib.sha256(raw).hexdigest() != r["sha256"]:
            raise ValueError(k)
        item = json.loads(raw)
        members = [i for g in item["members"] for i in g]
        if (item["locus"] != k or len(members) != calls[k].bit_count()
                or set(members) != {i for i in range(len(samples)) if calls[k] & (1 << i)}):
            raise ValueError(f"Alignment mask disagrees with graph at {k}")
        stats, filtered = measure(item, samples, maf, rate, second, stored, sources)
        if args.kovar_profiles:
            stats["discordant_loci"] = int(filtered != expected[k]-{None})
        totals.update(stats)
        report.append(dict(locus=k, **stats))
    if seen != calls.keys() or any(stored.values()) or any(next(s, None) for s in sources.values()):
        raise ValueError("Incomplete profile or alignment coverage")
    save(out/"profiles.tsv", report)
    return dict(native_maf=maf, filtered_maf=second, rate=rate, totals=totals,
                parity="unverified" if not args.kovar_profiles else
                "discordant" if totals["discordant_loci"] else "matching supplied calls")
