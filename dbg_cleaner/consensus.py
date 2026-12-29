"""Recover positions for repeated families left entirely without a seed."""
from collections import Counter, defaultdict

from .anchors import segments


def observations(parts, pending, active, loci):
    """One vote per sample and oriented interval. None denotes competing copies."""
    evidence = defaultdict(lambda: defaultdict(dict))
    for path, genes, circular in parts:
        sample = path["sample"]
        anchors = [i for i, g in enumerate(genes)
                   if g["locus"] in active and loci[g["locus"]]["copies"][sample] == 1
                   and "one_flank_match" not in g["flags"]]
        if len(anchors) < 2:
            continue
        if circular:
            anchors.append(anchors[0] + len(genes))
        for i, j in zip(anchors, anchors[1:]):
            if j == i + 1:
                continue
            left, right = genes[i], genes[j % len(genes)]
            if left["family"] == right["family"]:
                continue
            # Facing ends are invariant under reversal of the whole segment.
            site = tuple(sorted(((left["locus"], 3 if left["strand"] == "+" else 5),
                                 (right["locus"], 5 if right["strand"] == "+" else 3))))
            for k in range(i + 1, j):
                gene = genes[k % len(genes)]
                if gene["family"] in pending:
                    votes = evidence[gene["family"]][site]
                    if sample in votes:
                        if votes[sample] is not None:
                            votes[sample]["consensus_status"] = "competing_copies"
                        gene["consensus_status"] = "competing_copies"
                        votes[sample] = None
                    else:
                        gene["consensus_status"] = "insufficient_support"
                        votes[sample] = gene
    return evidence


def supported(sites):
    """Require replication plus a majority or replicated co-occurrence."""
    voters = {site: {s for s, g in votes.items() if g is not None}
              for site, votes in sites.items()}
    informative = set().union(*voters.values())
    recurrent = {site: votes for site, votes in voters.items() if len(votes) >= 2}
    for site, samples in recurrent.items():
        if (2 * len(samples) > len(informative)
                or any(len(samples & others) >= 2 for other, others in recurrent.items()
                       if other != site)):
            yield site, samples, len(informative)


def expand(paths, groups, pending, loci, identifier, allowed):
    """Freeze each accepted family's partition before using it in later rounds."""
    active = {key for key, locus in loci.items()
              if len(locus["copies"]) >= 2 and (allowed is None or locus["family"] in allowed)}
    report = dict(target_families=len(pending), starting_loci=sorted(active), rounds=[],
                  assigned=0, promoted=0)
    if not pending:
        return report
    parts = [part for part in segments(paths) if any(g["family"] in pending for g in part[1])]
    while pending:
        # Read a snapshot before making any assignments in this round.
        for family in pending:
            for copies in groups[family].values():
                for gene in copies:
                    gene["consensus_status"] = "no_anchor_pair"
        evidence = observations(parts, pending, active, loci)
        promoted = {}
        for family in sorted(pending):
            sites = evidence.get(family, {})
            accepted = []
            for site, samples, total in supported(sites):
                key = identifier("L", family, "consensus", site)
                accepted.append(key)
                loci[key] = dict(family=family, method="consensus", position=site,
                                 copies=Counter({s: 1 for s in samples}))
                promoted[key] = dict(family=family, support=len(samples), informative=total)
                for sample in samples:
                    gene = sites[site][sample]
                    gene["locus"] = key
                    gene["candidates"] = [key]
                    gene["flags"].remove("unresolved_position")
                    del gene["consensus_status"]
            if accepted:
                # Keep alternatives separate from positive calls.
                for copies in groups[family].values():
                    for gene in copies:
                        if not gene["locus"]:
                            gene["candidates"] = sorted(accepted)
                pending.remove(family)
        if not promoted:
            break
        active.update(promoted)
        report["rounds"].append(promoted)
        report["assigned"] += sum(row["support"] for row in promoted.values())
        report["promoted"] += len(promoted)
    return report
