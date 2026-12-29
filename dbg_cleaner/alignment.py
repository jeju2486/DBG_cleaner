"""Build locus-local alignments with one row per callable nucleotide allele."""
from collections import defaultdict
import csv
import hashlib
import json

from .parallel import ordered_jobs


def existing(path, calls, dna):
    """Only reuse an unambiguous sample-by-sequence match for the whole locus."""
    records = {}
    with path.open(encoding="utf-8-sig") as stream:
        for line in stream:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()
                if not name or name[0] in records:
                    return None
                chunks = records[name[0]] = []
            elif records:
                chunks.append(line.upper())
            else:
                return None
    if records.keys() != calls.keys():
        return None
    rows = {}
    for sample, aid in calls.items():
        seq = "".join(records[sample])
        if seq.replace("-", "") != dna[aid] or rows.setdefault(aid, seq) != seq:
            return None
    if len(set(map(len, rows.values()))) != 1:
        return None
    return [rows[a] for a in dna]


def align(job):
    import pymafft

    folder, file, item, calls, dna = job
    rows = None
    if len(dna) < 2:
        rows = list(dna.values())
        source = "invariant" if rows else "uncallable"
    elif file:
        rows = existing(file, calls, dna)
        source = str(file)
    if rows is None:
        source = "pymafft-fftns2"
        try:
            msa = pymafft.align(list(dna.values()), strategy="fftns2", seq_type="nuc", threads=1)
        except Exception as error:
            raise ValueError(f"Alignment failed for {item['locus']}: {error}") from error
        rows = [seq.upper() for _, seq in msa.to_tuples()]
    if [seq.replace("-", "") for seq in rows] != list(dna.values()) or len(set(map(len, rows))) > 1:
        raise ValueError(f"Alignment did not preserve alleles for {item['locus']}")
    item.update(source=source, rows=rows, ids=list(dna))
    content = json.dumps(item, separators=(",", ":")).encode()
    (folder / (item["locus"] + ".json")).write_bytes(content)
    return [item["locus"], item["family"], source, len(rows), hashlib.sha256(content).hexdigest()]


def cache(graph, folder, msa_dir, threads):
    import pymafft

    folder.mkdir(parents=True)
    samples = graph["samples"]
    by_locus = defaultdict(dict)
    observed = defaultdict(set)
    masked = {k: set(l["masked_carriers"]) for k, l in graph["loci"].items()}
    sample_index = {s: i for i, s in enumerate(samples)}
    for path in graph["paths"]:
        i = sample_index[path["sample"]]
        for g in path["occurrences"]:
            key, aid = g["locus"], g["allele"]
            if aid:
                observed[key].add(aid)
                if samples[i] not in masked[key]:
                    by_locus[key][i] = aid
    files = {}
    if msa_dir and msa_dir.is_dir():
        for p in msa_dir.iterdir():
            for suffix in (".aln.fas", ".aln.fasta", ".aln.fa", ".aln", ".fasta", ".fas"):
                if p.name.endswith(suffix) and p.is_file():
                    files.setdefault(p.name[:-len(suffix)], []).append(p)
                    break

    def jobs():
        # Fresh graphs use insertion order and reloaded graphs use sorted JSON keys.
        for key in sorted(graph["loci"]):
            locus = graph["loci"][key]
            calls = by_locus.pop(key, {})
            ids = sorted(set(calls.values()))
            dna = {a: graph["sequences"][graph["alleles"][a]["sequence"]] for a in ids}
            groups = defaultdict(list)
            for i, a in calls.items():
                groups[a].append(i)
            family = locus["family"]
            choices = files.get(family, [])
            item = dict(locus=key, family=family, carriers=len(locus["copies"]),
                        original=len(observed[key]), members=[groups[a] for a in ids])
            yield folder, choices[0] if len(choices) == 1 else None, item, {
                samples[i]: a for i, a in calls.items()}, dna

    with (folder / "alignment_index.tsv").open("x", newline="", encoding="utf8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["locus", "family", "source", "alleles", "sha256"])
        writer.writerows(ordered_jobs(align, jobs(), threads, len(graph["loci"])))
    meta = dict(samples=samples, pymafft=pymafft.__version__, strategy="fftns2", seq_type="nuc")
    (folder / "metadata.json").write_text(json.dumps(meta), encoding="utf8")
