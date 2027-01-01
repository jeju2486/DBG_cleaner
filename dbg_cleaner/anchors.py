"""Oriented anchor projections. Projected neighbours never become physical edges."""
from collections import Counter, defaultdict
from itertools import combinations


def blocked(path):
    """Older graphs have no localized spans and retain the original policy."""
    return bool(path.get("unlocalized", path["unplaced"]))


def segments(paths, *, recovery=False):
    for path in paths:
        if blocked(path) and not recovery:
            continue
        genes = path["occurrences"]
        if not genes:
            continue
        skip = {i for i,g in enumerate(genes) if not g["family"] or
                "tied_start" in g["flags"] or g.get("uncertain_span")}
        starts = set(path.get("break_before", ())) | skip
        if not starts:
            yield path, genes, path["circular"]
            continue
        # Rotate a circle at one break so the unaffected origin remains usable.
        offset = min(starts) if path["circular"] else 0
        part = []
        for j in range(len(genes)):
            i = (j + offset) % len(genes)
            if i in starts and part:
                yield path, part, False
                part = []
            if i not in skip:
                part.append(genes[i])
        if part:
            yield path, part, False


def junction(a, b):
    return tuple(sorted(((a["family"], 3 if a["strand"] == "+" else 5),
                         (b["family"], 5 if b["strand"] == "+" else 3))))


def scan(parts, anchors):
    borders = set()
    contexts = defaultdict(set)
    for _, genes, circle in parts:
        core = [g for g in genes if g["family"] in anchors]
        if len(core) < 2:
            continue
        if circle:
            core = [core[-1], *core, core[0]]
        for a, b in zip(core, core[1:]):
            borders.add(junction(a, b))
        for a, g, b in zip(core, core[1:], core[2:]):
            if a is not b:
                contexts[g["family"]].add(junction(a, b))
    return {f: sites & borders for f, sites in contexts.items()}


def distinct(sites):
    """Both flanking families must change, even under a reversal."""
    return any(len({f for f, _ in a + b}) == 4 for a, b in combinations(sites, 2))


def refine(paths, initial):
    parts = list(segments(paths))
    active = set(initial)
    rounds = []
    while True:
        evidence = scan(parts, active)
        proposed = {f for f, sites in evidence.items() if distinct(sites)}
        # Two candidates relying on each other cannot independently locate one another.
        conflicts = set()
        for f in proposed:
            for site in evidence[f]:
                for neighbor, _ in site:
                    if neighbor in proposed:
                        conflicts.update((f, neighbor))
        changed = proposed - conflicts
        rounds.append(dict(demoted={f: sorted(evidence[f]) for f in sorted(changed)},
                           competing=sorted(conflicts)))
        if not changed:
            break
        active -= changed

    traversals = []
    for path, genes, circle in parts:
        indices = [i for i, g in enumerate(genes) if g["family"] in active]
        if len(indices) < 2:
            continue
        if circle:
            indices.append(indices[0] + len(genes))
        for i, j in zip(indices, indices[1:]):
            left, right = genes[i], genes[j % len(genes)]
            middle = [genes[k % len(genes)] for k in range(i + 1, j)]
            site = junction(left, right)
            for g in middle:
                g["junction"] = site
            traversals.append(dict(sample=path["sample"], contig=path.get("contig"),
                                   ends=site, left=left.get("id"), right=right.get("id"),
                                   interior=[g.get("id") for g in middle]))
    return dict(initial=sorted(initial), retained=sorted(active), rounds=rounds,
                junctions=traversals)


def resolved_sites(by_sample, totals):
    """Require two independently occupied positions, or reciprocal family-free paths."""
    observed = Counter()
    coexisting = set()
    for copies in by_sample.values():
        counts = Counter(g["junction"] for g in copies if g.get("junction"))
        if any(n > 1 for n in counts.values()):
            return set()  # defer within-junction repeats to the local context resolver
        observed.update(counts)
        if len(counts) > 1:
            coexisting.update(counts)
    bypassed = {site for site, n in observed.items() if totals[site] > n}
    if distinct(bypassed):
        coexisting.update(bypassed)
    return coexisting
