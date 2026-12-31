"""Optional chromosome coordinates for the viewer. Never modify graph calls."""
from collections import Counter, defaultdict
from http.client import HTTPException
from pathlib import Path
from shutil import copyfileobj
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from .inputs import fasta, rc


# Versioned, complete circular chromosomes. Lengths guard against short downloads.
CHROMOSOMES = {
    "saureus": ("NC_007795.1", 2821361),
    "neisseria": ("NC_002946.2", 2153922),
    "klebsiella": ("NC_009648.1", 5315120),
}
ALIASES = {
    "staphylococcus_aureus": "saureus", "s_aureus": "saureus", "saureus_benchmark": "saureus",
    "neisseria_gonorrhoeae": "neisseria", "ngonorrhoeae": "neisseria",
    "klebsiella_pneumoniae": "klebsiella", "kpneumoniae": "klebsiella",
}


def read_reference(path, expected=None):
    records = fasta(path)
    if len(records) != 1:
        raise ValueError(f"{path}: expected one circular chromosome FASTA")
    name, dna = next(iter(records.items()))
    if expected and (name, len(dna)) != expected:
        raise ValueError(f"{path}: expected {expected[0]} ({expected[1]} bp), got {name} ({len(dna)} bp)")
    return name, dna


def resolve_reference(option, species, root):
    """Download only on an explicit auto request. Validate before publishing."""
    if option != "auto":
        path = Path(option)
        return path, read_reference(path)
    species = species.lower().replace("-", "_")
    expected = CHROMOSOMES.get(ALIASES.get(species, species))
    if not expected:
        raise ValueError(f"No default reference for {species}. Use --reference PATH.")
    accession, _ = expected
    folder = root / "assemblies" / "reference"
    path = folder / f"{accession}.fna"
    if path.exists():
        return path, read_reference(path, expected)
    print("Downloading NCBI chromosome", accession, "to", path, flush=True)
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
           f"?db=nuccore&id={accession}&rettype=fasta&retmode=text")
    folder.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=folder) as tmp:
        staged = Path(tmp) / path.name
        try:
            with urlopen(url, timeout=90) as source, staged.open("xb") as dest:
                copyfileobj(source, dest)
        except (OSError, HTTPException) as error:
            raise ValueError(f"Could not fetch {accession}. Supply --reference PATH. {error}") from error
        reference = read_reference(staged, expected)
        staged.replace(path)
    return path, reference


def matches(graph, dna):
    """Find complete exact allele matches on both strands, including the origin.

    Prefixes only accelerate lookup. Confirm the entire observed coding sequence
    and keep all possible positions, including loci sharing the same sequence.
    """
    size = len(dna)
    sequences = defaultdict(set)
    for allele in graph["alleles"].values():
        seq = graph["sequences"][allele["sequence"]]
        if len(seq) <= size:
            sequences[seq].add(allele["locus"])
    hits = defaultdict(set)
    if not sequences:
        return hits
    # Group lengths by prefix so large sets of SNP alleles need only one
    # substring lookup per distinct length. Short CDSs use their full length.
    index = defaultdict(lambda: defaultdict(set))
    for seq in sequences:
        prefix = seq[:20]
        index[len(prefix)][prefix].add(len(seq))
    extra = max(map(len, sequences)) - 1
    for strand, text in (("+", dna), ("-", rc(dna))):
        text += text[:extra]
        for width, buckets in index.items():
            for i in range(size):
                lengths = buckets.get(text[i:i+width])
                if not lengths:
                    continue
                for length in lengths:
                    start = i if strand == "+" else (size-i-length) % size
                    for key in sequences.get(text[i:i+length], ()):
                        hits[key].add((start, length, strand))
    return hits


def project(graph, layout, reference):
    """Orient supported intervals against unique single-copy reference anchors."""
    name, dna = reference
    size = len(dna)
    hits = matches(graph, dna)
    owners = Counter((start, length) for sites in hits.values() for start, length, _ in sites)
    conflicting = set(layout["ambiguous"])
    ambiguous = conflicting.copy()
    positions = layout["positions"]
    mapped = {}
    for key, sites in hits.items():
        start, length, strand = next(iter(sites))
        if len(sites) != 1 or owners[start, length] != 1 or key in ambiguous:
            ambiguous.add(key)
            continue
        mapped[key] = dict(method="exact", centre=(start+length/2) % size, length=length,
                           start=start+1, end=(start+length-1) % size+1, strand=strand)

    # Only directly matched consensus anchors can delimit inferred intervals.
    anchors = sorted((k for k in mapped if "rank" in positions.get(k, {})),
                     key=lambda k: (mapped[k]["centre"], k))
    successor = dict(zip(anchors, anchors[1:] + anchors[:1]))
    for arc, width, cycle in zip(layout["arcs"], layout["widths"], layout["cycles"]):
        order = [k for slot in arc for k in slot]
        indices = [i for i, k in enumerate(order) if k in successor]
        if not indices:
            continue
        if cycle and len(indices) > 1:
            indices.append(indices[0] + len(order))
        elif not cycle:
            # Only the immediate terminal neighbour gets a one-sided hint.
            for i, step in ((indices[0], -1), (indices[-1], 1)):
                if 0 <= i+step < len(order):
                    key, anchor = order[i+step], order[i]
                    if key not in hits and key not in ambiguous:
                        centre = mapped[anchor]["centre"]
                        mapped[key] = dict(method="near", centre=centre, length=positions[key]["length"],
                                           anchor=anchor)
        for i, j in zip(indices, indices[1:]):
            a, b = order[i], order[j % len(order)]
            forward = positions[a]["direction"] == mapped[a]["strand"]
            left, right = (a, b) if forward else (b, a)
            if (forward != (positions[b]["direction"] == mapped[b]["strand"])
                    or successor[left] != right):
                continue
            start = mapped[left]["centre"]
            span = (mapped[right]["centre"] - start) % size
            # With sparse anchors, never project through the long way around.
            if not 0 < span < size / 2:
                continue
            base = positions[a]["centre"]
            distance = positions[b]["centre"] + (width if j >= len(order) else 0) - base
            for m in range(i+1, j):
                key = order[m % len(order)]
                # Shared sequence alone cannot identify a particular copy.
                # Its flanks can still identify a unique neighbourhood.
                if key in mapped or key in conflicting:
                    continue
                offset = positions[key]["centre"] + (width if m >= len(order) else 0) - base
                f = offset / distance
                mapped[key] = dict(method="between", centre=(start + (f if forward else 1-f)*span) % size,
                                   length=positions[key]["length"], left=left, right=right)
                ambiguous.discard(key)

    counts = Counter(p["method"] for p in mapped.values())
    print(f"Reference {name} ({size:,} bp): {counts['exact']} exact, {counts['between']} between "
          f"anchors, {counts['near']} one-sided, {len(graph['loci'])-len(mapped)} off ring", flush=True)
    return dict(name=name, length=size, positions=mapped, ambiguous=sorted(ambiguous))
