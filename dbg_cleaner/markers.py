"""Exact marker evidence on assembly coordinates, independent of allele calling."""
from bisect import bisect_left, bisect_right
from collections import defaultdict

from .graph import identifier
from .inputs import DNA, fasta, rc, reader


def catalogue(path):
    units = {}
    if path:
        with reader(path) as stream:
            for line in stream:
                fields = line.split()
                if not fields or (not units and fields in (["unitig", "sequence"], ["unitig_id", "sequence"])):
                    continue
                if len(fields) != 2 or fields[0] in units or not set(fields[1].upper()) <= DNA:
                    raise ValueError(f"{path}: expected unique unitig ID and ACGT sequence")
                units[fields[0]] = fields[1].upper()
        if not units:
            raise ValueError("Empty unitig catalogue")
    return units


def matcher(units):
    patterns = defaultdict(list)
    for uid, seq in units.items():
        reverse = rc(seq)
        patterns[seq].append((uid, "+" if seq != reverse else "both"))
        if seq != reverse:
            patterns[reverse].append((uid, "-"))
    try:
        import ahocorasick
    except ImportError:
        def search(text):
            for word, labels in patterns.items():
                pos = text.find(word)
                while pos >= 0:
                    yield pos + len(word) - 1, (len(word), labels)
                    pos = text.find(word, pos + 1)
        return "str.find", search
    machine = ahocorasick.Automaton()
    for word, labels in patterns.items():
        machine.add_word(word, (len(word), labels))
    machine.make_automaton()
    return "pyahocorasick", machine.iter


def regions(path):
    """Index closed spans. Duplicate the first turn for origin-spanning hits."""
    spans = []
    for g in path["occurrences"]:
        spans.append((g["start"], g["end"], g["id"], g))
    for g, step in zip(path["occurrences"], path["steps"]):
        if step["interval"]:
            spans.append((g["end"] + 1, g["end"] + step["gap"], step["interval"], None))
    if path["circular"]:
        n = path["length"]
        # The gap after a wrapping CDS can lie entirely in the second turn.
        shifted = [(a - n, b - n, k, g) for a, b, k, g in spans if b > n]
        spans += [(a + n, b + n, k, g) for a, b, k, g in spans if a <= n]
        spans += shifted
    spans.sort(key=lambda x: x[0])
    starts = [a for a, *_ in spans]
    width = max((b - a + 1 for a, b, *_ in spans), default=0)

    def overlap(start, stop):
        first = bisect_left(starts, start - width + 1)
        last = bisect_right(starts, stop)
        return [span for span in spans[first:last] if span[1] >= start]
    return overlap


def map_units(graph, samples, units, emit):
    graph["unitigs"] = units
    markers = graph["markers"] = {}
    positives = defaultdict(set)
    ambiguous = defaultdict(set)
    if not units:
        graph["matcher"] = None
        return positives, ambiguous
    graph["matcher"], search = matcher(units)
    longest = max(map(len, units.values()))
    current = None
    for path in graph["paths"]:
        sample, contig, n = path["sample"], path["contig"], path["length"]
        if current != sample:
            assembly, gff, _ = samples[sample]
            genome = fasta(assembly, embedded=assembly == gff)
            current = sample
        text = genome[contig]
        if path["circular"]:
            text += text[:longest - 1]
        overlap = regions(path)
        for last, (length, labels) in search(text):
            start, stop = last - length + 2, last + 1
            if start > n or length > n:
                continue
            hits = overlap(start, stop)
            ids = [k for _, _, k, _ in hits]
            gene, status = None, "outside"
            if len(hits) == 1 and hits[0][0] <= start and hits[0][1] >= stop:
                gene = hits[0][3]
                status = "interval" if gene is None else "assigned" if gene["locus"] else "unresolved"
            elif hits:
                status = "boundary_or_overlap"
            for uid, strand in labels:
                mid = None
                if status == "assigned":
                    mid = identifier("M", gene["locus"], uid)
                    link = markers.setdefault(mid, dict(locus=gene["locus"], unitig=uid, alleles=set()))
                    if gene["allele"]:
                        link["alleles"].add(gene["allele"])
                    positives[mid].add(sample)
                elif status == "boundary_or_overlap":
                    for a, b, _, g in hits:
                        if g and g["locus"] and a <= start and stop <= b:
                            ambiguous[identifier("M", g["locus"], uid)].add(sample)
                emit([sample, contig, start, (stop - 1) % n + 1, int(stop > n), uid, strand,
                      status, ",".join(ids), mid, gene["allele"] if gene else None])
    for marker in markers.values():
        marker["alleles"] = sorted(marker["alleles"])
    return positives, ambiguous
