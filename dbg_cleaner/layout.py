"""Display-only coordinates derived from observed oriented anchor intervals."""
from array import array
from collections import defaultdict
from statistics import median

from .anchors import segments


def centre_distance(first, gene, path):
    """Half the two CDS lengths plus the signed distance between their edges."""
    gap = gene["start"] - first["end"] - 1
    if path["circular"] and gene["start"] < first["start"]:
        gap += path["length"]
    return gap + (first["end"] - first["start"] + gene["end"] - gene["start"] + 2) / 2


def backbone(graph):
    retained = set(graph["anchoring"]["retained"])
    ids = {v["family"]: k for k, v in graph["loci"].items() if v["family"] in retained}
    sample_bits = {s: 1 << i for i, s in enumerate(graph["samples"])}
    votes = defaultdict(int)
    contexts = defaultdict(lambda: defaultdict(int))
    routes = defaultdict(int)
    lengths = defaultdict(lambda: array("d"))
    spans = defaultdict(lambda: array("d"))
    fractions = defaultdict(lambda: array("d"))
    for path, genes, circular in segments(graph["paths"]):
        for g in genes:
            if g["locus"]:
                lengths[g["locus"]].append(g["end"] - g["start"] + 1)
        indices = [i for i, g in enumerate(genes) if g["family"] in retained and g["locus"]]
        if len(indices) < 2:
            continue
        if circular:
            indices.append(indices[0] + len(genes))
        bit = sample_bits[path["sample"]]
        for i, j in zip(indices, indices[1:]):
            a, b = genes[i], genes[j % len(genes)]
            left = (a["locus"], 3 if a["strand"] == "+" else 5)
            right = (b["locus"], 5 if b["strand"] == "+" else 3)
            if any(genes[k % len(genes)]["family"] in retained for k in range(i+1, j)):
                continue
            site = tuple(sorted((left, right)))
            votes[site] |= bit
            distance = centre_distance(a, b, path)
            if distance > 0:
                spans[site].append(distance)
            interior = []
            for k in range(i + 1, j):
                g = genes[k % len(genes)]
                key = g["locus"]
                if key:
                    contexts[key][site] |= bit
                    offset = centre_distance(a, g, path)
                    if 0 < offset < distance:
                        # Measure in canonical orientation, even on reversed contigs.
                        fractions[site, key].append((offset if left < right else distance-offset) / distance)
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
        if (a, b) in spans and n >= 2 and 2*n > max(totals[a].bit_count(), totals[b].bit_count()):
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
    positions, intervals, arcs, widths, cycles = {}, {}, [], [], []
    for number, chain in enumerate(sorted(chains, key=lambda x: (-len(x), x)), 1):
        arc = []
        # Open chains include the two terminal half genes. A cycle already
        # includes them in its closing interval, which is counted exactly once.
        cycle = chain[0] in links
        centre = 0 if cycle else median(lengths[chain[0][0]]) / 2
        for rank, (key, entry) in enumerate(chain, 1):
            positions[key] = dict(segment=number, rank=rank, direction="+" if entry == 5 else "-",
                                  centre=centre, length=median(lengths[key]))
            arc.append([key])
            next_end = links.get((key, 8-entry))
            if next_end:
                site = tuple(sorted(((key, 8-entry), next_end)))
                span = median(spans[site])
                intervals[site] = (number, key, next_end[0], arc[-1], span)
                centre += span
        arcs.append(arc)
        cycles.append(cycle)
        widths.append(centre if cycle else centre + positions[key]["length"] / 2)
    for key, sites in sorted(contexts.items()):
        if len(sites) != 1:
            continue
        site, bits = next(iter(sites.items()))
        if site in intervals and (site, key) in fractions:
            number, a, b, slot, span = intervals[site]
            fraction = median(fractions[site, key])
            if site[0][0] != a:
                fraction = 1 - fraction
            slot.append(key)
            positions[key] = dict(segment=number, between=[a,b], support=bits.bit_count(),
                                  centre=positions[a]["centre"] + span * fraction,
                                  length=median(lengths[key]))

    # Store each distinct route once, including conflicting and singleton traversals.
    evidence = []
    for (a, b), bits in sorted(votes.items()):
        evidence.append([a, b, bits.bit_count(), links.get(a) == b])
    alternatives = []
    for (site, interior), bits in sorted(routes.items(), key=lambda x: (-x[1].bit_count(), str(x[0]))):
        a, b = site
        if site in intervals and a[0] != intervals[site][1]:
            a, b = b, a
            interior = [(key, -sign) for key, sign in reversed(interior)]
        alternatives.append([a, b, interior, bits.bit_count()])
    for _, _, _, slot, _ in intervals.values():
        slot[1:] = sorted(slot[1:], key=lambda k: positions[k]["centre"])
    # Put a cycle's display seam between loci, never through its first anchor.
    for arc, width, cycle in zip(arcs, widths, cycles):
        if cycle:
            shift = (width - positions[arc[-1][-1]]["centre"]) / 2
            for slot in arc:
                for key in slot:
                    positions[key]["centre"] += shift
    return dict(arcs=arcs, widths=widths, cycles=cycles, positions=positions, links=evidence, routes=alternatives,
                ambiguous=sorted(k for k, sites in contexts.items() if len(sites) > 1))
