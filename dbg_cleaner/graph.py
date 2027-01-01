"""Occurrence paths are primary. Loci and bidirected edges are projections."""
import hashlib
import json
from collections import Counter, defaultdict

from .inputs import DNA, SUFFIXES, annotate, load_sample, panaroo, rc, table
from .anchors import blocked, refine, resolved_sites
from .consensus import expand, recover
from .parallel import ordered_jobs


def identifier(kind, *parts):
    raw = json.dumps(parts, ensure_ascii=False, separators=(",", ":")).encode()
    return kind + hashlib.sha256(raw).hexdigest()[:24]


def sequence_index(sequences):
    def intern(dna):
        if not dna:
            return None
        sid = "S" + hashlib.sha256(dna.encode()).hexdigest()
        sequences[sid] = dna
        return sid
    return intern


def slice_span(dna, offset, length):
    """Read a validated zero-based span, including a possible origin crossing."""
    if length <= 0:
        return ""
    if offset >= len(dna):
        offset -= len(dna)
    stop = offset + length
    if stop <= len(dna):
        return dna[offset:stop]
    return dna[offset:] + dna[:stop - len(dna)]


def locate(matches, genome, affected, circles):
    """Return a unique full-length span, never a replacement CDS or family call."""
    sequences = {r["dna"] for r in matches}
    if len(sequences) != 1:
        return None
    dna = sequences.pop()
    if not dna or not set(dna) <= DNA:
        return None
    hit = None
    for contig in affected:
        text = genome[contig]
        if len(dna) > len(text):
            continue
        if contig in circles:
            text += text[:len(dna)-1]
        for query in {dna, rc(dna)}:
            i = text.find(query)
            if i >= 0:
                if hit or text.find(query, i+1) >= 0:
                    return None
                hit = dict(contig=contig, start=i+1, end=i+len(dna))
    return hit


def local_breaks(path, spans):
    """Cut across unknown intervals, including overlaps and wrapped features."""
    length = path["length"]
    shifts = (-length, 0, length) if path["circular"] else (0,)
    intervals = [(s["start"]+d, s["end"]+d) for s in spans for d in shifts]
    genes = path["occurrences"]
    for g in genes:
        if any(a <= g["end"] and b >= g["start"] for a,b in intervals):
            g["uncertain_span"] = True
    cuts = []
    for i, step in enumerate(path["steps"]):
        j = (i+1) % len(genes)
        left, right = genes[i], genes[j]
        stop = right["start"] + (length if step["origin"] else 0)
        if (left.get("uncertain_span") or right.get("uncertain_span") or
                any(a < stop and b > left["end"] for a,b in intervals)):
            cuts.append(j)
    path["break_before"] = sorted(cuts)


def observed_paths(sample, sources, annotate_cds):
    """Build paths from the original assembly, independently of the family caller."""
    paths, sequences = [], {}
    intern = sequence_index(sequences)
    genome, annotations = load_sample(sample, *sources)
    circles = sources[2]
    for contig, dna in genome.items():
        genes = annotations[contig]
        path = dict(sample=sample, contig=contig, length=len(dna), circular=contig in circles,
                    occurrences=genes, steps=[], unplaced=[])
        paths.append(path)
        for i, g in enumerate(genes):
            g.update(id=identifier("O", sample, contig, i), ordinal=i + 1,
                     family=None, locus=None, allele=None, candidates=[])
            span = slice_span(dna, g["start"] - 1, g["end"] - g["start"] + 1)
            if g["kind"] == "CDS":
                annotate_cds(g, contig, span, intern)
            else:
                g["sequence"] = intern(span)
        for i, left in enumerate(genes):
            wrap = i + 1 == len(genes)
            if wrap and not path["circular"]:
                break
            right = genes[(i + 1) % len(genes)]
            stop = right["start"] - 1
            gap = stop + (len(dna) if wrap else 0) - left["end"]
            seq = slice_span(dna, left["end"], gap)
            path["steps"].append(dict(left=left["id"], right=right["id"], origin=wrap,
                                      gap=gap, sequence=intern(seq), edge=None, interval=None))
    return genome, paths, sequences


def sample_paths(job):
    sample, sources, members, data = job
    circles = sources[2]
    by_token = defaultdict(list)
    unplaced = []

    def assign_cds(g, contig, span, intern):
        annotate(g, contig, span, members, data, intern)
        for token in g["tokens"]:
            by_token[token].append(g)

    genome, paths, sequences = observed_paths(sample, sources, assign_cds)
    intern = sequence_index(sequences)
    for matches in by_token.values():
        if len(matches) > 1:
            for g in matches:
                g["family"] = None
                g["flags"].append("nonunique_membership")
    spans = defaultdict(list)
    for token in sorted(members.keys() - by_token.keys()):
        matches = [row for s in SUFFIXES if token.endswith(s)
                   for row in data.get(token.removesuffix(s), [])]
        contigs = {r["contig"] for r in matches}
        affected = contigs if contigs and contigs <= genome.keys() else set(genome)
        span = locate(matches, genome, affected, circles)
        if span:
            affected = {span["contig"]}
            spans[span["contig"]].append(span)
        unplaced.append(dict(sample=sample, token=token, families=sorted(members[token]),
                             span=span,
                             reason="refound_unplaced" if "refound" in token else "no_gff_match",
                             evidence=[dict(contig=r["contig"], annotation=r["annotation"],
                                            cluster=r["cluster"], sequence=intern(r["dna"]))
                                       for r in matches]))
        for path in paths:
            if path["contig"] in affected:
                path["unplaced"].append(token)
                missing = path.setdefault("unlocalized", [])
                if not span:
                    missing.append(token)
                    path["unlocalized_families"] = sorted(
                        set(path.get("unlocalized_families", ())) | members[token])
    for path in paths:
        if path["contig"] in spans:
            local_breaks(path, spans[path["contig"]])
    return paths, unplaced, sequences


def read_paths(samples, folder, sequences, threads):
    members, data = panaroo(folder, samples)
    paths, unplaced = [], []
    # Release each sample's Panaroo index as it enters the bounded queue.
    jobs = ((name, sources, members.pop(name), data.pop(name)) for name, sources in samples.items())
    for part, missing, dna in ordered_jobs(sample_paths, jobs, threads, len(samples)):
        paths.extend(part)
        unplaced.extend(missing)
        sequences.update(dna)
    return paths, unplaced


def end(gene, side, field="locus"):
    """The end facing a physical side of a gene, invariant to contig reversal."""
    if not gene or not gene[field]:
        return None
    five_prime = (gene["strand"] == "+") == (side == "left")
    return (gene[field], 5 if five_prime else 3)


def contexts(paths, repeated):
    for path in paths:
        genes = path["occurrences"]
        cuts = set(path.get("break_before", ()))
        for i, gene in enumerate(genes):
            def flank(j, side):
                if blocked(path) or gene.get("uncertain_span") or "tied_start" in gene["flags"]:
                    return None
                if not path["circular"] and not 0 <= j < len(genes):
                    return None
                neighbor = genes[j % len(genes)]
                if (max(i,j) % len(genes) in cuts or neighbor.get("uncertain_span")
                        or neighbor["family"] in repeated or "tied_start" in neighbor["flags"]):
                    return None
                return end(neighbor, side, "family")

            pair = (flank(i - 1, "right"), flank(i + 1, "left"))
            gene["context"] = pair[::-1] if gene["strand"] == "-" else pair


def placements(path):
    result = {}
    if path:
        for row in table(path, {"sample", "feature", "position"}):
            key = (row["sample"], row["feature"])
            if key in result or not all((*key, row["position"])):
                raise ValueError(f"Invalid position mapping {key}")
            result[key] = row["position"]
    return result


def repeat_groups(by_sample):
    """Group witnessed contexts only when one end stays fixed and copies never collide."""
    observed = defaultdict(set)
    by_end = defaultdict(set)
    for sample, copies in by_sample.items():
        counts = Counter(g["context"] for g in copies if all(g["context"]))
        if len(counts) < 2:
            continue
        for pair, count in counts.items():
            if count == 1:
                observed[pair].add(sample)
                for side in enumerate(pair):
                    by_end[side].add(pair)

    remaining = set(observed)
    while remaining:
        todo = [remaining.pop()]
        component = set()
        while todo:
            pair = todo.pop()
            component.add(pair)
            for side in enumerate(pair):
                neighbors = by_end[side] & remaining
                remaining -= neighbors
                todo.extend(neighbors)
        counts = Counter(s for pair in component for s in observed[pair])
        if max(counts.values()) == 1 and any(len(set(side)) == 1 for side in zip(*component)):
            yield sorted(component)


def assign(paths, external, audit=None, allowed=None, excluded=()):
    """Refine core anchors before resolving junction and within-junction copies."""
    groups = defaultdict(lambda: defaultdict(list))
    mapped_families = set()
    samples = {p["sample"] for p in paths}
    blocked = set(excluded)
    for path in paths:
        for g in path["occurrences"]:
            g.pop("junction", None)
            if not g["family"]:
                blocked.update(g.get("families", ()))
            if g["family"]:
                groups[g["family"]][path["sample"]].append(g)
                if (path["sample"], g["feature"]) in external:
                    mapped_families.add(g["family"])
    repeated = {f for f, by_sample in groups.items() if any(len(v) > 1 for v in by_sample.values())}
    initial = {f for f, by_sample in groups.items() if len(by_sample) == len(samples)}
    initial -= repeated | mapped_families | blocked
    if allowed is not None:
        if not allowed or allowed - initial:
            raise ValueError(f"Expected eligible single-copy anchor families, invalid: {sorted(allowed - initial)}")
        initial &= allowed
    report = refine(paths, initial)
    if audit is not None:
        audit.update(report)
    retained = set(report["retained"])
    displaced = initial - retained
    totals = Counter(t["ends"] for t in report["junctions"])
    positions = {f: resolved_sites(v, totals) for f, v in groups.items()
                 if f not in mapped_families and f not in retained}
    contexts(paths, repeated | mapped_families | displaced | {f for f, v in positions.items() if v})
    loci = {}

    for family, by_sample in groups.items():
        def locus(method, position):
            key = identifier("L", family, method, position)
            if key not in loci:
                loci[key] = dict(family=family, method=method, position=position, copies=Counter())
            return key

        seeds = {}
        by_end = defaultdict(set)
        sites = {site: locus("junction", site) for site in sorted(positions.get(family, ()))}
        if family in repeated and family not in mapped_families and not sites:
            for contexts_at_position in repeat_groups(by_sample):
                key = locus("oriented_flanks", contexts_at_position)
                for pair in contexts_at_position:
                    seeds[pair] = key
                    for side in enumerate(pair):
                        by_end[side].add(key)
        for sample, copies in by_sample.items():
            for g in copies:
                if family in mapped_families:
                    label = external.pop((sample, g["feature"]), None)
                    if label:
                        g["locus"] = locus("external", label)
                elif sites or family in displaced:
                    g["locus"] = sites.get(g.get("junction"))
                    g["candidates"] = [g["locus"]] if g["locus"] else sorted(sites.values())
                elif family not in repeated:
                    g["locus"] = locus("single_copy_family", None)
                else:
                    pair = g["context"]
                    compatible = {v for side in enumerate(pair) for v in by_end.get(side, ())}
                    g["candidates"] = sorted(compatible or set(seeds.values()))
                    if pair in seeds:
                        g["locus"] = seeds[pair]
                    elif len(compatible) == 1:
                        g["locus"] = next(iter(compatible))
                        g["flags"].append("one_flank_match")
            # Do not assign two competing partial contexts to one inferred position.
            proposed = Counter(g["locus"] for g in copies if g["locus"])
            for g in copies:
                if proposed[g["locus"]] > 1 and "one_flank_match" in g["flags"]:
                    g["locus"] = None
                    g["flags"].append("competing_copies")
                if g["locus"]:
                    loci[g["locus"]]["copies"][sample] += 1
                else:
                    g["flags"].append("unresolved_position")
    if external:
        raise ValueError(f"Unknown or ambiguous mapped feature {next(iter(external))}")
    pending = repeated - mapped_families - {l["family"] for l in loci.values()}
    expansion = expand(paths, groups, pending, loci, identifier, allowed)
    expansion["recovery"] = recover(paths, loci, retained, expansion)
    if audit is not None:
        audit["expansion"] = expansion
    return loci


def project(paths, sequences, intern):
    edges, intervals, alleles = {}, {}, {}
    for path in paths:
        sample = path["sample"]
        genes = path["occurrences"]
        for g in genes:
            if g["locus"] and set(g["flags"]) <= {"one_flank_match", "tied_start", "refound"}:
                aid = identifier("A", g["locus"], g["sequence"])
                g["allele"] = aid
                alleles[aid] = dict(locus=g["locus"], sequence=g["sequence"])
        high_water = (max((g["end"] - path["length"] for g in genes), default=0)
                      if path["circular"] else 0)
        for i, step in enumerate(path["steps"]):
            left, right = genes[i], genes[(i + 1) % len(genes)]
            high_water = max(high_water, left["end"])
            if blocked(path):
                step["reason"] = "unplaced_on_contig"
            elif (i+1) % len(genes) in path.get("break_before", ()):
                step["reason"] = "unplaced_interval"
            elif any("tied_start" in g["flags"] for g in (left, right)):
                step["reason"] = "ambiguous_order"
            elif not (left["locus"] and right["locus"]):
                step["reason"] = "break_or_unresolved_flank"
            elif high_water > left["end"]:
                step["reason"] = "nested_overlap"
            else:
                ends = (end(left, "right"), end(right, "left"))
                canonical = tuple(sorted(ends))
                key = identifier("E", canonical)
                edge = edges.setdefault(key, dict(ends=canonical, support=[], samples=set()))
                edge["support"].append([left["id"], right["id"]])
                edge["samples"].add(sample)
                step["edge"] = key
                gap = step["gap"]
                step["kind"] = "overlap" if gap < 0 else "abutting" if gap == 0 else "intergenic"
                if gap > 0:
                    dna = sequences[step["sequence"]]
                    if ends != canonical:
                        dna = rc(dna)
                    if ends[0] == ends[1]:
                        dna = min(dna, rc(dna))
                    seq = intern(dna)
                    iid = identifier("I", key, seq)
                    step["interval"] = iid
                    intervals[iid] = dict(edge=key, sequence=seq, callable=set(dna) <= DNA)
    for edge in edges.values():
        edge["samples"] = sorted(edge["samples"])
        edge["n_samples"] = len(edge["samples"])
    return edges, intervals, alleles


def mask_carriers(paths, unplaced, loci):
    """A single observed allele is insufficient if another copy could belong here."""
    uncertain = defaultdict(set)
    scoped = defaultdict(set)
    for entry in unplaced:
        for family in entry["families"]:
            uncertain[family].add(entry["sample"])
    callable_at = defaultdict(set)
    for path in paths:
        sample = path["sample"]
        for g in path["occurrences"]:
            if not g["locus"] and g.get("mask_candidates"):
                for key in g["mask_candidates"]:
                    scoped[key].add(sample)
            elif not g["locus"]:
                for family in g.get("families", []):
                    uncertain[family].add(sample)
            elif g["allele"] and loci[g["locus"]]["copies"][sample] == 1:
                callable_at[g["locus"]].add(sample)
    for key, locus in loci.items():
        ok = callable_at[key] - uncertain.get(locus["family"], set()) - scoped[key]
        locus["masked_carriers"] = sorted(locus["copies"].keys() - ok)


def build(samples, folder, positions=None, anchors=None, threads=1):
    sequences = {}
    intern = sequence_index(sequences)
    paths, unplaced = read_paths(samples, folder, sequences, threads)
    allowed = None
    if anchors is not None:
        allowed = {s.strip() for s in anchors.read_text(encoding="utf-8-sig").splitlines() if s.strip()}
    audit = {}
    excluded = {f for r in unplaced for f in r["families"]}
    loci = assign(paths, placements(positions), audit, allowed, excluded)
    edges, intervals, alleles = project(paths, sequences, intern)
    mask_carriers(paths, unplaced, loci)
    return dict(schema="dbg-cleaner-1", samples=list(samples), paths=paths, unplaced=unplaced,
                anchoring=audit,
                loci=loci, edges=edges, intervals=intervals, alleles=alleles, sequences=sequences)
