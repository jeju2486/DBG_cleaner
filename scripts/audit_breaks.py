"""Matched abstract paths. No sequence, annotation or family calling step."""
from collections import Counter, defaultdict
import random
import statistics

from dbg_cleaner.graph import assign, mask_carriers


def run(mode, seed):
    rng = random.Random(seed)
    paths, truth = [], {}
    for i in range(40):
        sample = str(i)
        tokens = "A B C X1 Y1 D E F G H X2 Y2 I J K L".split()
        if i % 4 == 0:
            tokens.remove("X1")
        if i % 5 == 0:
            tokens.remove("Y2")
        candidates = list(range(1, len(tokens)))
        if mode == "near":
            candidates = [j for j in candidates if any(len(t)>1 for t in tokens[j-1:j+1])]
        cuts = sorted(rng.sample(candidates, 2)) if mode != "complete" else []
        start = 0
        for stop in cuts + [len(tokens)]:
            genes = []
            for token in tokens[start:stop]:
                uid = (sample, token)
                gene = dict(id=uid, family=token[0], families=[token[0]], feature=token,
                            strand="+", flags=[], locus=None)
                genes.append(gene)
                truth[uid] = gene
            paths.append(dict(sample=sample, occurrences=genes, circular=False, unplaced=[]))
            start = stop
    loci = assign(paths, {})
    for g in truth.values():
        g["allele"] = g["locus"]
    mask_carriers(paths, [], loci)
    return {uid: g["locus"] for uid, g in truth.items()}, loci


def best(counts):
    top = counts.most_common(2)
    if len(top) == 1 or top[0][1] > top[1][1]:
        return top[0][0]


def score(base, test):
    before, original = base
    after, loci = test
    if before.keys() != after.keys():
        raise ValueError("Family calls changed")
    forward, reverse = defaultdict(Counter), defaultdict(Counter)
    for uid, left in before.items():
        right = after[uid]
        if left and right:
            forward[left][right] += 1
            reverse[right][left] += 1
    pairs = {k: best(v) for k, v in forward.items() if best(v) and best(reverse[best(v)]) == k}
    inverse = {v: k for k,v in pairs.items()}
    gains = losses = misplaced = unknown = 0
    for a,b in pairs.items():
        x,y = set(original[a]["copies"]), set(loci[b]["copies"])
        gains += len(y-x)
        losses += len(x-y)
    for uid,k in after.items():
        if k:
            if k not in inverse or before[uid] not in pairs:
                unknown += 1
            else:
                misplaced += inverse[k] != before[uid]
    # Adjacent copies are both truly present in this fixed subset. Measure
    # covariance of resolution failures even if a whole locus disappears.
    failures = [(after[s,"X1"] is None, after[s,"Y1"] is None)
                for s,t in before if t == "X1"]
    joint = sum(a and b for a,b in failures)
    x,y = map(statistics.mean, zip(*failures))
    return dict(joint_unresolved=joint, failure_covariance=joint/len(failures)-x*y,
                gains=gains, losses=losses, masked=sum(len(v["masked_carriers"]) for v in loci.values()),
                unresolved=sum(not v for v in after.values()), misplaced=misplaced,
                splits=sum(len(v)>1 for v in forward.values()), merges=sum(len(v)>1 for v in reverse.values()),
                unmatched_before=len(original)-len(pairs), unmatched_after=len(loci)-len(pairs),
                unalignable_copies=unknown)


def trials():
    base = run("complete", 0)
    calls = base[0]
    if None in calls.values() or len(set(calls.values())) != len(base[1]) or any(
            len({k for (_,t),k in calls.items() if t == token}) != 1 for _,token in calls
            ) or len(base[1]) != len({t for _,t in calls}):
        raise ValueError("Complete assignments disagree with truth")
    reports = []
    summary = dict(copies=len(calls), loci=len(base[1]), complete=score(base,base))
    for mode in ("random", "near"):
        values = [score(base, run(mode, seed)) for seed in range(20)]
        reports.extend(dict(mode=mode, seed=i, **v) for i,v in enumerate(values))
        summary[mode] = {key: [min(xs), statistics.median(xs), max(xs)]
                         for key in values[0] for xs in [[v[key] for v in values]]}
    return reports, summary
