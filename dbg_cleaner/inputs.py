"""Read the annotation layer. Keep every CDS, including those absent from Panaroo."""
import csv
import gzip
from collections import Counter, defaultdict
from urllib.parse import unquote

DNA = set("ACGT")
IUPAC = "ACGTRYSWKMBDHVN"
COMPLEMENT = str.maketrans(IUPAC, "TGCAYRSWMKVHDBN")


def rc(dna):
    return dna.translate(COMPLEMENT)[::-1]


def reader(path):
    opener = gzip.open if path.suffix == ".gz" else open
    return opener(path, "rt", encoding="utf-8-sig", newline="")


def table(path, required, delimiter="\t"):
    with reader(path) as stream:
        rows = csv.DictReader(stream, delimiter=delimiter)
        header = [s.strip() for s in rows.fieldnames or []]
        if len(header) != len(set(header)) or not set(required) <= set(header):
            raise ValueError(f"{path}: need unique columns including {sorted(required)}")
        rows.fieldnames = header
        for row in rows:
            if None in row or None in row.values():
                raise ValueError(f"{path}:{rows.line_num}: wrong field count")
            yield {k: v.strip() for k, v in row.items()}


def manifest(path):
    samples = {}
    for row in table(path, {"sample", "assembly", "gff"}):
        name = row["sample"]
        if not name or name in samples or not row["assembly"] or not row["gff"]:
            raise ValueError(f"Invalid or duplicate sample {name!r}")
        circles = {s.strip() for s in row.get("circular", "").split(",") if s.strip()}
        samples[name] = (path.parent / row["assembly"], path.parent / row["gff"], circles)
    if not samples:
        raise ValueError("Empty manifest")
    return samples


def has_embedded_fasta(path):
    with reader(path) as stream:
        return any(line.strip() == "##FASTA" for line in stream)


def declared_circles(path):
    """Read explicit GFF3 topology, never infer it from an out-of-bounds CDS."""
    circles = set()
    with reader(path) as stream:
        for line in stream:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or "Is_circular=true" not in line:
                continue
            cols = line.rstrip().split("\t")
            if (len(cols) == 9 and cols[2] == "region" and cols[3] == "1"
                    and "Is_circular=true" in cols[8].split(";")):
                circles.add(cols[0])
    return circles


def fasta(path, *, embedded=False):
    records = {}
    with reader(path) as stream:
        if embedded and not any(line.strip() == "##FASTA" for line in stream):
            raise ValueError(f"{path}: no embedded ##FASTA section")
        for line in stream:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                ids = line[1:].split()
                if not ids or ids[0] in records:
                    raise ValueError(f"{path}: invalid or duplicate contig ID")
                chunks = records[ids[0]] = []
            elif not records or not set(line.upper()) <= set(IUPAC):
                raise ValueError(f"{path}: invalid assembly")
            else:
                chunks.append(line.upper())
    if not records or not all(records.values()):
        raise ValueError(f"{path}: empty assembly or contig")
    return {key: "".join(parts) for key, parts in records.items()}


def panaroo(folder, samples):
    """Index original membership tokens and retain potentially competing matches."""
    members = {s: defaultdict(set) for s in samples}
    data = {s: defaultdict(list) for s in samples}
    for row in table(folder / "gene_presence_absence.csv", {"Gene", *samples}, ","):
        if not row["Gene"]:
            raise ValueError("Empty Panaroo family")
        for s in samples:
            for token in row[s].split(";"):
                if token.strip():
                    members[s][token.strip()].add(row["Gene"])
    path = folder / "gene_data.csv"
    if path.exists():
        for row in table(path, {"gff_file", "dna_sequence"}, ","):
            if row["gff_file"] not in samples:
                continue
            ids = (row.get("annotation_id", ""), row.get("clustering_id", ""))
            if not any(ids):
                raise ValueError("Missing Panaroo annotation and clustering IDs")
            record = dict(annotation=ids[0], cluster=ids[1], contig=row.get("scaffold_name"),
                          dna=row["dna_sequence"].upper())
            for key in set(ids) - {""}:
                data[row["gff_file"]][key].append(record)
    return members, data


def check_sample(job):
    name, sources = job
    try:
        load_sample(name, *sources)
    except (ValueError, OSError) as exc:
        return f"{name}: {exc}"
    return None


def load_sample(sample, assembly, gff, circles):
    genome = fasta(assembly, embedded=assembly == gff)
    if circles - genome.keys():
        raise ValueError(f"{sample}: unknown circular contigs {circles - genome.keys()}")
    return genome, features(gff, genome, assembly, circles)


def features(path, genome, assembly, circles=()):
    result = defaultdict(list)
    counts = Counter()
    with reader(path) as stream:
        for line_no, line in enumerate(stream, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) != 9:
                raise ValueError(f"{path}:{line_no}: expected 9 GFF3 columns")
            contig, _, kind, start, end, _, strand, phase, raw = cols
            if kind == "region" and contig in circles and "Is_circular=true" in raw.split(";"):
                if int(start) != 1 or int(end) != len(genome[contig]):
                    raise ValueError(f"{path}:{line_no}: circular region for {contig!r} "
                                     f"disagrees with the FASTA length in {assembly}")
            if kind not in {"CDS", "gap", "assembly_gap"}:
                continue
            start, end = int(start), int(end)
            if contig not in genome:
                examples = list(genome)[:3]
                raise ValueError(f"{path}:{line_no}: contig {contig!r} missing in {assembly}. "
                                 f"First FASTA IDs: {examples}")
            size = len(genome[contig])
            # A GFF3 origin-spanning feature uses a virtual end past the
            # last base. Preserve it, but accept at most one revolution.
            limit = start + size - 1 if contig in circles else size
            if not (1 <= start <= size and start <= end <= limit):
                raise ValueError(f"{path}:{line_no}: {contig!r} interval {start}..{end} "
                                 f"outside 1..{len(genome[contig])} in {assembly}")
            attrs = dict(field.split("=", 1) for field in raw.split(";") if "=" in field)
            key = unquote(attrs.get("ID", ""))
            flags = []
            if kind != "CDS":
                flags.append("assembly_gap")
            else:
                counts[key] += 1
                if phase != "0" or (end - start + 1) % 3:
                    flags.append("incomplete_frame")
                if attrs.get("partial", "00").lower() not in {"00", "0", "false"}:
                    flags.append("partial")
                if "pseudo" in attrs or "pseudogene" in attrs:
                    flags.append("pseudo")
            result[contig].append(dict(feature=key, kind=kind, start=start, end=end,
                                       strand=strand, line=line_no, flags=flags))
    for genes in result.values():
        genes.sort(key=lambda g: (g["start"], g["end"], g["line"]))
        starts = Counter(g["start"] for g in genes)
        for g in genes:
            if counts[g["feature"]] > 1 and g["feature"]:
                g["flags"].append("split_or_duplicate_id")
            if starts[g["start"]] > 1:
                g["flags"].append("tied_start")
    return result


SUFFIXES = ("", "_len", "_pseudo", "_len_pseudo", "_stop")


def annotate(g, contig, sequence, members, data, intern):
    flags = g["flags"]
    key = g["feature"]
    rows = data.get(key, [])
    aliases = {key, *(r["annotation"] for r in rows), *(r["cluster"] for r in rows)} - {""}
    tokens = {a + suffix for a in aliases for suffix in SUFFIXES if a + suffix in members}
    families = sorted({family for t in tokens for family in members[t]})
    if not families:
        flags.append("no_family")
    if len(families) > 1 or len(rows) > 1 or len(tokens) > 1:
        flags.append("conflicting_ids")
    if tokens - aliases:
        flags.append("panaroo_qc")
    if any("refound" in a for a in aliases):
        flags.append("refound")
    if g["strand"] not in ("+", "-"):
        flags.append("unknown_strand")
    dna = rc(sequence) if g["strand"] == "-" else sequence
    if not set(dna) <= DNA:
        flags.append("ambiguous_bases")
    if any(r["dna"] and r["dna"] != dna for r in rows):
        flags.append("sequence_disagreement")
    if any(r["contig"] and r["contig"] != contig for r in rows):
        flags.append("contig_disagreement")
    evidence = [dict(annotation=r["annotation"], cluster=r["cluster"], contig=r["contig"],
                     sequence=intern(r["dna"])) for r in rows]
    g.update(families=families, tokens=sorted(tokens), panaroo=evidence, sequence=intern(dna))
    if len(families) == 1 and not {"conflicting_ids", "split_or_duplicate_id",
                                   "contig_disagreement", "unknown_strand"} & set(flags):
        g["family"] = families[0]
