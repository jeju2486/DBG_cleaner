"""Learn a fixed regional map from a panel and place each isolate independently."""
from collections import Counter, defaultdict
from itertools import groupby

from .anchors import junction
from .graph import identifier, local_breaks, mask_carriers, observed_paths, project, sequence_index
from .inputs import DNA, fasta, rc, table
from .parallel import ordered_jobs


def genes(path):
    """Accept both write_genomes and projection tables. IDs alone need not be unique."""
    required = {"gene", "family", "partition", "contig", "start", "stop", "strand"}
    for row in table(path, required):
        start, stop = int(row["start"]), int(row["stop"])
        if (not row["family"] or not row["contig"] or not row["gene"] or
                min(start, stop) < 1 or row["strand"] not in ("+", "-")):
            raise ValueError(f"{path}: malformed CDS at {row['contig']}:{start}")
        yield dict(gene=row["gene"], family=row["family"], partition=row["partition"].lower(),
                   contig=row["contig"], start=start, end=stop, strand=row["strand"],
                   rgp=row.get("RGP", ""), spot=row.get("Spot", ""))


def contigs(path):
    ordered = sorted(genes(path), key=lambda r: (r["contig"], r["start"], r["end"]))
    for name, rows in groupby(ordered, key=lambda r: r["contig"]):
        yield name, list(rows)


def pairs(rows, circle):
    for i in range(len(rows)-1):
        yield i, i+1
    if circle and len(rows) >= 2:
        yield len(rows)-1, 0


def learn(tables, samples):
    """A landmark is persistent, single-copy throughout and has a conserved side."""
    families, candidates = {}, None
    neighbors = defaultdict(set)
    for sample, path in sorted(tables.items()):
        counts = Counter()
        for name, rows in contigs(path):
            circle = name in samples[sample][2]
            for i, g in enumerate(rows):
                f = g["family"]
                if families.setdefault(f, g["partition"]) != g["partition"]:
                    raise ValueError(f"Inconsistent PPanGGOLiN partition for {f}")
                counts[f] += 1
                if g["partition"] != "persistent":
                    continue
                for step in (-1, 1):
                    j = i + step
                    if circle or 0 <= j < len(rows):
                        other = rows[j % len(rows)]
                        side = step if g["strand"] == "+" else -step
                        neighbors[f, side].add((other["family"], g["strand"] == other["strand"]))
        unique = {f for f,n in counts.items() if n == 1 and families[f] == "persistent"}
        candidates = unique if candidates is None else candidates & unique
    anchors = {f for f in candidates or () if any(len(neighbors[f, side]) == 1 for side in (-1, 1))}
    # A family between two variable insertion boundaries must not split the region.
    sites = {}
    for sample, path in sorted(tables.items()):
        for name, rows in contigs(path):
            markers = [g for g in rows if g["family"] in anchors]
            for i,j in pairs(markers, name in samples[sample][2]):
                a,b = markers[i], markers[j]
                ends = junction(a,b)
                if ends not in sites:
                    sites[ends] = dict(id=identifier("R", ends), ends=ends, support=0,
                                       example=dict(sample=sample, contig=name,
                                                    left=a["start"], right=b["start"], wrap=j == 0))
                sites[ends]["support"] += 1
    if not sites:
        raise ValueError("Panel has no supported landmark pairs. Check GFFs, partitions and panel diversity.")
    # One fixed display axis per release. It never votes on placement.
    sample = min(tables)
    assembly, gff, _ = samples[sample]
    genome = fasta(assembly, embedded=assembly == gff)
    name = max(genome, key=lambda c: len(genome[c]))
    positions = {g["family"]: [g["start"], g["end"], g["strand"]] for g in genes(tables[sample])
                 if g["contig"] == name and g["family"] in anchors}
    axis = dict(sample=sample, contig=name, length=len(genome[name]), positions=positions)
    return dict(families=families, landmarks=sorted(anchors), axis=axis,
                regions=[sites[pair] for pair in sorted(sites)])


def read_isolate(job):
    """Recover DNA and original IDs by coordinate, including circular CDSs."""
    sample, sources, path = job
    rows = defaultdict(list)
    for r in genes(path):
        rows[r["contig"], r["start"], r["strand"]].append(r)

    def annotate(g, contig, span, intern):
        dna = rc(span) if g["strand"] == "-" else span
        g.update(sequence=intern(dna), families=[], tokens=[], context=(None, None))
        if not set(dna) <= DNA:
            g["flags"].append("ambiguous_bases")

    genome, paths, sequences = observed_paths(sample, sources, annotate)
    matched = 0
    for p in paths:
        by_location = Counter((g["start"], g["end"], g["strand"]) for g in p["occurrences"]
                              if g["kind"] == "CDS")
        for g in p["occurrences"]:
            if g["kind"] != "CDS":
                continue
            key = p["contig"], g["start"], g["strand"]
            possible = rows.get(key, [])
            hits = [r for r in possible if r["end"] == g["end"] or
                    (p["circular"] and g["end"] > p["length"] and
                     r["end"] == g["end"] - p["length"])]
            if len(hits) > 1 or by_location[g["start"], g["end"], g["strand"]] > 1:
                hits = [r for r in hits if r["gene"] == g["feature"]]
            if len(hits) != 1 or "split_or_duplicate_id" in g["flags"]:
                g["flags"].append("no_unique_projection")
                continue
            r = hits[0]
            possible.remove(r)
            matched += 1
            g.update(family=r["family"], families=[r["family"]], tokens=[r["gene"]],
                     partition=r["partition"], rgp=r["rgp"], spot=r["spot"])
    if not matched:
        raise ValueError(f"{sample}: no PPanGGOLiN CDS matches the supplied GFF coordinates")
    unplaced = []
    spans = defaultdict(list)
    by_contig = {p["contig"]: p for p in paths}
    for group in rows.values():
        for r in group:
            if r["contig"] not in genome:
                raise ValueError(f"{sample}: unknown projected contig {r['contig']}")
            p = by_contig[r["contig"]]
            start, end = r["start"], r["end"]
            if p["circular"] and end < start:
                end += p["length"]
            if (start > p["length"] or not start <= end < start + p["length"] or
                    (not p["circular"] and end > p["length"])):
                raise ValueError(f"{sample}: invalid projection span for {r['gene']}")
            span = dict(contig=p["contig"], start=start, end=end)
            spans[p["contig"]].append(span)
            p["unplaced"].append(r["gene"])
            p["unlocalized"] = []
            unplaced.append(dict(sample=sample, source="ppanggolin", token=r["gene"],
                                 span=span, families=[r["family"]], evidence=[r], reason="projection_mismatch"))
    for name, intervals in spans.items():
        local_breaks(by_contig[name], intervals)
    return paths, unplaced, sequences


def windows(path, anchors):
    """Only consecutive, unique landmarks on one uninterrupted path can bracket a copy."""
    items = path["occurrences"]
    cuts = set(path.get("break_before", ()))
    idx = [i for i,g in enumerate(items) if g["family"] in anchors]
    for i,j in pairs(idx, path["circular"]):
        a,b = items[idx[i]], items[idx[j]]
        middle = (items[idx[i]+1:idx[j]] if j else items[idx[i]+1:] + items[:idx[j]])
        if (any(g["ordinal"]-1 in cuts for g in [*middle,b]) or
                any(g["kind"] != "CDS" or "tied_start" in g["flags"] for g in [a,b,*middle])):
            continue
        yield a, b, middle


def build(samples, tables, atlas, threads):
    """Each copy is keyed by map release, family and oriented landmark interval."""
    paths, unplaced, sequences, loci = [], [], {}, {}
    anchors = set(atlas["landmarks"])
    sites = {tuple(map(tuple, s["ends"])): s for s in atlas["regions"]}
    coverage = defaultdict(set)
    known = atlas["families"]
    jobs = ((s, src, tables[s]) for s,src in samples.items())
    for part, missing, dna in ordered_jobs(read_isolate, jobs, threads, len(samples)):
        paths.extend(part)
        unplaced.extend(missing)
        sequences.update(dna)
        sample = part[0]["sample"]
        copies = Counter(g["family"] for p in part for g in p["occurrences"] if g["family"])
        copies.update(f for r in missing for f in r["families"])
        unique = {f for f,n in copies.items() if n == 1 and f in anchors}
        for p in part:
            for g in p["occurrences"]:
                # Query-only Cloud labels are local to a projection batch.
                if g["family"] and g["family"] not in known:
                    g["projected_family"] = g["family"]
                    g["family"] = None
                    g["families"] = []
                    g["flags"].append("novel_family")
            for a,b,middle in windows(p, anchors):
                if a["family"] not in unique or b["family"] not in unique:
                    continue
                site = sites.get(junction(a,b))
                if site is None:
                    continue
                a["region"] = b["region"] = "landmark"
                for g in middle:
                    if g["family"]:
                        g["region"] = site["id"]
                if all(g["family"] for g in middle):
                    coverage[site["id"]].add(sample)
        for p in part:
            for g in p["occurrences"]:
                f = g["family"]
                if not f:
                    continue
                region = g.get("region")
                if not region:
                    g["flags"].append("unresolved_position")
                    continue
                k = identifier("L", atlas["id"], region, f)
                if k not in loci:
                    loci[k] = dict(family=f, method="landmark" if f in anchors else "regional",
                                   position=region, copies=Counter())
                loci[k]["copies"][sample] += 1
                g["locus"] = k
                g["candidates"] = [k]
    if not loci:
        raise ValueError("No supported map intervals. Check the map species and projection.")
    for locus in loci.values():
        # Missing landmarks or an unspanned interval cannot support an absence.
        seen = coverage[locus["position"]]
        locus["region_covered"] = "".join("1" if s in seen or s in locus["copies"] else "0"
                                           for s in samples)
    edges, intervals, alleles = project(paths, sequences, sequence_index(sequences))
    mask_carriers(paths, unplaced, loci)
    audit = dict(initial=sorted(anchors), retained=sorted(anchors))
    info = dict(id=atlas["id"], species=atlas["species"], version=atlas["version"],
                regions=len(sites), tool=atlas["tool"])
    axis = atlas["axis"]
    first = {s["id"]: s["example"] for s in sites.values()
             if s["example"]["sample"] == axis["sample"] and s["example"]["contig"] == axis["contig"]}
    return dict(schema="dbg-cleaner-1", samples=list(samples), paths=paths, unplaced=unplaced,
                anchoring=audit, species_map=info, map_axis=dict(axis, regions=first),
                loci=loci, edges=edges, intervals=intervals,
                alleles=alleles, sequences=sequences)
