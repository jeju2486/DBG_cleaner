"""Display-only coordinates derived from observed oriented anchor intervals."""
from collections import defaultdict

from .anchors import segments


def backbone(graph):
    retained = set(graph["anchoring"]["retained"])
    ids = {v["family"]: k for k, v in graph["loci"].items() if v["family"] in retained}
    sample_bits = {s: 1 << i for i, s in enumerate(graph["samples"])}
    votes = defaultdict(int)
    contexts = defaultdict(lambda: defaultdict(int))
    routes = defaultdict(int)
    for path, genes, circular in segments(graph["paths"]):
        indices = [i for i, g in enumerate(genes) if g["family"] in retained]
        if len(indices) < 2:
            continue
        if circular:
            indices.append(indices[0] + len(genes))
        bit = sample_bits[path["sample"]]
        for i, j in zip(indices, indices[1:]):
            a, b = genes[i], genes[j % len(genes)]
            left = (a["locus"], 3 if a["strand"] == "+" else 5)
            right = (b["locus"], 5 if b["strand"] == "+" else 3)
            site = tuple(sorted((left, right)))
            votes[site] |= bit
            interior = []
            for k in range(i + 1, j):
                g = genes[k % len(genes)]
                key = g["locus"]
                if key:
                    contexts[key][site] |= bit
                sign = 1 if g["strand"] == "+" else -1
                interior.append((key, sign if left < right else -sign))
            if left > right:
                interior.reverse()
            routes[site, tuple(interior)] |= bit

    # Each facing end must independently prefer the other by a strict majority.
    totals = defaultdict(int)
    for (a, b), bits in votes.items():
        totals[a] |= bits
        totals[b] |= bits
    links = {}
    for (a, b), bits in votes.items():
        n = bits.bit_count()
        if n >= 2 and 2*n > max(totals[a].bit_count(), totals[b].bit_count()):
            links[a], links[b] = b, a

    # Traverse from open ends first. Cut cycles at a deterministic display seam.
    ends = sorted((key, side) for key in ids.values() for side in (3, 5))
    seen, chains = set(), []
    for start in [e for e in ends if e not in links] + ends:
        key, entry = start
        chain = []
        while key not in seen:
            seen.add(key)
            chain.append((key, entry))
            exit_end = (key, 8-entry)
            if exit_end not in links:
                break
            key, entry = links[exit_end]
        if len(chain) > 1:
            chains.append(chain)
    positions, intervals, arcs = {}, {}, []
    for number, chain in enumerate(sorted(chains, key=lambda x: (-len(x), x)), 1):
        arc = []
        for rank, (key, entry) in enumerate(chain, 1):
            positions[key] = dict(segment=number, rank=rank, direction="+" if entry == 5 else "-")
            arc.append([key])
            next_end = links.get((key, 8-entry))
            if next_end:
                site = tuple(sorted(((key, 8-entry), next_end)))
                intervals[site] = (number, rank, key, next_end[0], arc[-1])
        arcs.append(arc)
    for key, sites in sorted(contexts.items()):
        if len(sites) != 1:
            continue
        site, bits = next(iter(sites.items()))
        if site in intervals:
            number, rank, a, b, slot = intervals[site]
            slot.append(key)
            positions[key] = dict(segment=number, between=[a,b], support=bits.bit_count())

    # Store each distinct route once, including conflicting and singleton traversals.
    evidence = []
    for (a, b), bits in sorted(votes.items()):
        evidence.append([a, b, bits.bit_count(), links.get(a) == b])
    alternatives = []
    # Prefer the most supported observed order inside a slot. Unshared
    # alternatives get display space only, never extra adjacency edges.
    within = defaultdict(dict)
    for (site, interior), bits in sorted(routes.items(), key=lambda x: (-x[1].bit_count(), str(x[0]))):
        a, b = site
        if site in intervals:
            if a[0] != intervals[site][2]:
                a, b = b, a
                interior = [(key, -sign) for key, sign in reversed(interior)]
            for key, _ in interior:
                within[site].setdefault(key, len(within[site]))
        alternatives.append([a, b, interior, bits.bit_count()])
    for site, (_, _, _, _, slot) in intervals.items():
        slot[1:] = sorted(slot[1:], key=within[site].get)
    return dict(arcs=arcs, positions=positions, links=evidence, routes=alternatives,
                ambiguous=sorted(k for k, sites in contexts.items() if len(sites) > 1))
