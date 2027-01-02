"""Family evidence from PPanGGOLiN occurrences, independent of graph placement."""
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
import gzip
import hashlib
from itertools import combinations
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from zipfile import Path as ZipPath, ZIP_DEFLATED, ZipFile

from .alignment import align
from .carriage import matrix, records, rows, save
from .graph import identifier
from .parallel import ordered_jobs
from .rerun import Run, digest, signature
from .variation import filter_cache


class Family:
    def __init__(self):
        self.loci = []
        self.copies = Counter()
        self.sequences = Counter()  # sequence ID -> samples with a reliable CDS
        self.positive = self.conflict = self.placed = self.multiple = 0
        self.regional_negative = None
        self.common_mask = None

    def add(self, gene, sample, bit):
        self.copies[sample] += 1
        if self.copies[sample] > 1:
            self.multiple |= bit
        # A matching PPanGGOLiN row and intact CDS suffice, even at a path end.
        # Retain questionable detections as evidence against calling a zero.
        if (not gene["sequence"] or gene["strand"] not in ("+", "-") or
                set(gene["flags"]) - {"unresolved_position", "tied_start"}):
            self.conflict |= bit
            return
        self.positive |= bit
        self.sequences[gene["sequence"]] |= bit

    def states(self, eligible):
        negative = (self.regional_negative or 0) & ~(self.positive | self.conflict)
        # Preserve observations separately from eligibility. Without independent
        # calibration do not add positives alone to the association denominator.
        if eligible is None:
            callable_c = self.positive | negative
            association = callable_c & (self.common_mask or 0)
        else:
            association = eligible & (~self.conflict | self.positive)
            callable_c = self.positive | association
        callable_a = self.positive & ~(self.conflict | self.multiple)
        return callable_c, association, callable_a, negative


def eligibility(path, samples, map_id, families):
    """Only explicitly validated family/sample cells qualify in calibrated mode."""
    if path is None:
        return None
    masks = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        if next(reader, []) != ["map_id", "family", *samples]:
            raise ValueError("Eligibility needs map_id, family and exact ordered sample columns")
        for row in reader:
            if len(row) != 2 + len(samples) or row[0] != map_id or row[1] not in families:
                raise ValueError(f"{path}:{reader.line_num}: wrong map, family or sample count")
            if row[1] in masks or set(row[2:]) - {"0", "1"}:
                raise ValueError(f"{path}:{reader.line_num}: duplicate family or nonbinary eligibility")
            masks[row[1]] = int("".join(row[:1:-1]), 2)
    if not masks:
        raise ValueError("Empty eligibility file")
    return masks


def collect(root, samples, map_id, calls, masks):
    families = defaultdict(Family)
    catalog = set()
    for row in rows(root/"graph/locus_regions.tsv"):
        k = row["locus"]
        if (row["map_id"] != map_id or k in catalog or k not in calls or
                k not in masks or calls[k] & ~masks[k]):
            raise ValueError(f"Inconsistent regional input at {k}")
        catalog.add(k)
        f = families[row["family"]]
        f.loci.append(k)
        f.placed |= calls[k]
        f.common_mask = masks[k] if f.common_mask is None else f.common_mask & masks[k]
        absent = masks[k] & ~calls[k]
        f.regional_negative = absent if f.regional_negative is None else f.regional_negative & absent
    if catalog != calls.keys() or catalog != masks.keys():
        raise ValueError("Regional catalogue and matrices differ")

    indices = {s:i for i,s in enumerate(samples)}
    sequences = {}
    skipped = Counter()
    sizes = defaultdict(list)
    qc = defaultdict(Counter)
    # graph.json uses sorted, indent=2 JSON. Paths precede the sequence store.
    # Keep only coding sequences used by families, never the full graph.
    def lines(stream):
        section = None
        order = []
        source_map = None
        for line in stream:
            if line.startswith('  "'):
                section = line.split('"')[1]
            elif section == "sequences" and line.startswith('    "S'):
                sid, _, value = line.strip().rstrip(",").partition(": ")
                sid = sid[1:-1]
                if sid in sequences:
                    dna = json.loads(value)
                    if (not dna or len(dna) % 3 or set(dna) - set("ACGT") or
                            "S"+hashlib.sha256(dna.encode()).hexdigest() != sid):
                        raise ValueError(f"Invalid family sequence: {sid}")
                    sequences[sid] = dna
                continue
            elif section == "samples" and line.startswith('    "'):
                order.append(json.loads(line.rstrip().rstrip(",")))
            elif section == "species_map" and line.startswith('    "id":'):
                source_map = json.loads(line.partition(":")[2].rstrip().rstrip(","))
            yield line
        if order != samples or source_map != map_id:
            raise ValueError("Graph sample order or map differs from the carriage inputs")

    with (root/"graph/graph.json").open(encoding="utf8") as stream:
        for kind, record in records(lines(stream)):
            if kind not in ("paths", "unplaced"):
                continue
            i = indices[record["sample"]]
            bit = 1 << i
            if kind == "unplaced":
                for name in record["families"]:
                    families[name].conflict |= bit
                continue
            sizes[i].append(record["length"])
            counts = qc[i]
            for gene in record["occurrences"]:
                if gene["kind"] != "CDS":
                    continue
                counts["cds"] += 1
                counts["partial"] += "partial" in gene["flags"]
                counts["unmatched"] += not gene["family"]
                name = gene["family"]
                if not name:
                    for candidate in gene.get("families", ()):
                        families[candidate].conflict |= bit
                    skipped["novel" if "novel_family" in gene["flags"] else "unmatched"] += 1
                    continue
                f = families[name]
                f.add(gene, i, bit)
                if gene["sequence"] in f.sequences:
                    sequences.setdefault(gene["sequence"], None)
    if not families or None in sequences.values():
        raise ValueError("Missing family evidence or sequence data in graph")
    quality = []
    for i,sample in enumerate(samples):
        total = sum(sizes[i])
        span = 0
        if not total:
            raise ValueError(f"No path lengths for {sample}")
        for n50 in sorted(sizes[i], reverse=True):
            span += n50
            if 2*span >= total:
                break
        quality.append(dict(sample=sample, graph_paths=len(sizes[i]), graph_bp=total,
                            graph_n50=n50, cds=qc[i]["cds"], partial=qc[i]["partial"],
                            no_stable_family=qc[i]["unmatched"]))
    return families, sequences, dict(skipped), quality


def export(folder, samples, map_id, families, sequences, validated, threads):
    import pymafft

    def bits(mask):
        return format(mask, f"0{len(samples)}b")[::-1]

    alignments = folder/"alignments"
    alignments.mkdir()
    totals = Counter()
    with ExitStack() as stack:
        def writer(name, header):
            path = folder/name
            opener = gzip.open if name.endswith(".gz") else open
            stream = stack.enter_context(opener(path, "xt", encoding="utf8", newline=""))
            put = csv.writer(stream, delimiter="\t", lineterminator="\n").writerow
            put(header)
            return put

        table = writer("families.tsv", "id family regional_loci positive inferred_absent unknown "
                       "recovered_positive multiple_cds allele_callable".split())
        matrices = {field: writer(field+".tsv", ["id", *samples]) for field in
                    "carriage carriage_states carriage_callable association_callable allele_callable "
                    "uncertain regional_negative copy_counts".split()}
        alleles = writer("alleles.tsv.gz", ["id", *samples])
        index = writer("allele_index.tsv", ["allele", "id", "family", "sequence_id", "observed", "callable"])
        alignment = writer("alignments/alignment_index.tsv", ["locus","family","source","alleles","sha256"])

        def jobs():
            for name in sorted(families):
                f = families[name]
                key = identifier("L", map_id, "family", name)
                yes = f.positive
                valid, assoc, single, negative = f.states(None if validated is None else validated.get(name, 0))
                fields = dict(positive=yes.bit_count(), inferred_absent=(valid & ~yes).bit_count(),
                              unknown=len(samples)-valid.bit_count(),
                              recovered_positive=(yes & ~f.placed).bit_count(),
                              multiple_cds=f.multiple.bit_count(), allele_callable=single.bit_count())
                totals.update(fields)
                table([key, name, ",".join(f.loci), *fields.values()])
                for field, value in (("carriage", yes), ("carriage_callable", valid),
                                     ("association_callable", assoc), ("allele_callable", single),
                                     ("uncertain", f.conflict), ("regional_negative", negative)):
                    matrices[field]([key, *bits(value)])
                matrices["carriage_states"]([key, *(y if v=="1" else "NA" for y,v in zip(bits(yes),bits(valid)))])
                matrices["copy_counts"]([key, *(f.copies[i] for i in range(len(samples)))])
                dna, groups = {}, []
                for sid in sorted(f.sequences):
                    aid = identifier("A", key, sid)
                    observed = f.sequences[sid]
                    usable = observed & single
                    alleles([aid, *bits(observed)])
                    index([aid, key, name, sid, observed.bit_count(), usable.bit_count()])
                    if usable:
                        dna[aid] = sequences[sid]
                        members = []
                        while usable:
                            low = usable & -usable
                            members.append(low.bit_length()-1)
                            usable ^= low
                        groups.append(members)
                item = dict(locus=key, family=name, carriers=yes.bit_count(),
                            original=len(f.sequences), members=groups)
                yield alignments, None, item, {}, dna

        for result in ordered_jobs(align, jobs(), threads, len(families)):
            alignment(result)
    meta = dict(samples=samples, pymafft=pymafft.__version__, strategy="fftns2", seq_type="nuc")
    (alignments/"metadata.json").write_text(json.dumps(meta), encoding="utf8")
    return dict(totals)


def support(calls, masks, maf, n):
    """Descriptive carriage-only comparison, before distance or association testing."""
    retained, enough = [], []
    for key, positive in calls.items():
        valid = masks[key]
        yes, no = positive & valid, valid & ~positive
        minor = min(yes.bit_count(), no.bit_count())
        if minor and minor / valid.bit_count() >= maf:
            retained.append(valid)
            if minor >= 40:
                enough.append((yes, no))
    pairs = sum((a & x).bit_count() >= 20 and (a & y).bit_count() >= 20 and
                (b & x).bit_count() >= 20 and (b & y).bit_count() >= 20
                for (a,b),(x,y) in combinations(enough, 2))
    usable = sum(mask.bit_count() for mask in masks.values())
    return dict(features=len(calls), callable=usable, excluded=n*len(calls)-usable,
                retained=len(retained), distinct_masks=len(set(retained)),
                at_least_40_each_state=len(enough), pairs_at_least_20_each_cell=pairs)


def inputs(root, dataset):
    """Bind standalone and integrated exports to exactly the same regional inputs."""
    regional = Run(root, dataset)
    summary = json.loads((root/"carriage/summary.json").read_bytes())
    map_id = summary["map_id"]
    checks = summary["carriage_sensitivity"]
    expected = {"graph/carriage.tsv": checks["carriage_sha256"],
                "carriage/carriage_callable.tsv": checks["mask_sha256"]}
    files = {}
    for name in [*expected, "graph/locus_regions.tsv", "graph/graph.json", "carriage/summary.json"]:
        value = digest(root/name)
        if regional.path.exists():
            stage = regional.stages.get(name.split("/")[0], {})
            if not stage.get("key") or stage["files"].get(name) != value:
                raise ValueError(f"Incomplete or changed regional input: {name}")
        if value != expected.get(name, value):
            raise ValueError(f"Regional hash mismatch for {name}")
        files[name] = value
    if regional.path.exists() and regional.stages.get("projection", {}).get("map_id") != map_id:
        raise ValueError("Projection and carriage map differ")
    with (root/"graph/carriage.tsv").open(encoding="utf8") as stream:
        samples = stream.readline().rstrip().split("\t")[1:]
    if not samples or len(set(samples)) != len(samples) or len(samples) != summary["samples"]:
        raise ValueError("Invalid regional sample list")
    return map_id, samples, files


def compact_alignments(state):
    """Archive only receipt-owned family alignments after a successful analysis."""
    stage = state.stages["families"]
    files = stage["files"]
    packed = {name:h for name,h in files.items() if name.startswith("alignments/")}
    if not packed:
        return
    archive = state.product("families", "alignments.zip")
    if archive.exists():
        raise ValueError(f"Refusing to overwrite {archive}")
    with TemporaryDirectory(dir=state.root) as tmp:
        path = Path(tmp)/archive.name
        with ZipFile(path, "x", compression=ZIP_DEFLATED, compresslevel=1) as z:
            for name in packed:
                z.write(state.product("families", name), name)
        with ZipFile(path) as z:
            for name, expected in packed.items():
                if hashlib.sha256(z.read(name)).hexdigest() != expected:
                    raise ValueError(f"Alignment changed while packing: {name}")
        files[archive.name] = digest(path)
        path.rename(archive)
    stage["packed"] = packed
    for name in packed:
        del files[name]
    state.save()
    for name, expected in packed.items():
        path = state.product("families", name)
        if digest(path) == expected:
            path.unlink()
    folder = state.root/"alignments"
    if not any(folder.iterdir()):
        folder.rmdir()
    print("Packed family alignments:", archive)


def run(root, args):
    """Called under the existing dataset lock. Only publish into family/."""
    import pymafft

    print("Checking regional inputs for family calls:", root, flush=True)
    map_id, samples, files = inputs(root, args.species)
    dest = root/"family"
    if dest.is_symlink():
        raise ValueError(f"Refusing linked family output: {dest}")
    eligibility_path = args.family_eligibility
    if eligibility_path and eligibility_path.resolve().is_relative_to(dest.resolve()):
        raise ValueError("Keep the eligibility input outside the family output directory")
    evidence = digest(eligibility_path) if eligibility_path else None
    state = Run(dest, args.species)
    old = state.stages.get("families", {})
    if args.re_run and old.get("eligibility_sha256") and evidence is None:
        raise ValueError("Supply the previous --family-eligibility file to resume this calibrated run.")
    if old.get("map_id", map_id) != map_id:
        raise ValueError("Existing family calls belong to a different map. Choose a separate collection.")
    build = signature(files, evidence, pymafft.__version__,
                      sources=["family.py", "alignment.py", "carriage.py"])
    # 042a649 exported identical calls and alignments before ZIP support.
    legacy = signature(files, evidence, pymafft.__version__, sources=["alignment.py", "carriage.py"],
                       source_prefix=["1ef75d6584777d15ccdf74c180369fbc2fc53252f1187479442ec5b961b14f3e"])
    if old.get("key") == legacy:
        build = legacy
    calls = matrix(root/"graph/carriage.tsv", samples)
    masks = matrix(root/"carriage/carriage_callable.tsv", samples)
    if not state.matches("families", build):
        start = perf_counter()
        print("Collecting family evidence and aligning callable alleles", flush=True)
        families, sequences, skipped, quality = collect(root, samples, map_id, calls, masks)
        validated = eligibility(eligibility_path, samples, map_id, families)
        dest.mkdir(exist_ok=True)
        with TemporaryDirectory(dir=dest) as tmp:
            save(Path(tmp)/"sample_qc.tsv", quality)
            totals = export(Path(tmp), samples, map_id, families, sequences, validated, args.threads)
            state.publish("families", build, Path(tmp), totals=totals, skipped=skipped, map_id=map_id,
                          seconds=perf_counter()-start, inputs=files, eligibility_sha256=evidence)
        del families, sequences

    stage = state.stages["families"]
    # Packing is a storage change only. Preserve the logical analysis key.
    logical = {name:h for name,h in stage["files"].items() if name != "alignments.zip"}
    logical.update(stage.get("packed", {}))
    key = signature(build, logical, args.maf, args.min_call_rate, sources=["variation.py"])
    if not state.matches("family_analysis", key):
        start = perf_counter()
        with TemporaryDirectory(dir=dest) as tmp:
            out = Path(tmp)
            with ExitStack() as stack:
                cache = dest/"alignments"
                if stage.get("packed"):
                    cache = ZipPath(stack.enter_context(ZipFile(dest/"alignments.zip")))/"alignments"
                counts = filter_cache(cache, out/"analysis", args.maf, args.min_call_rate)
            family_calls = matrix(dest/"carriage.tsv", samples)
            family_masks = matrix(dest/"carriage_callable.tsv", samples)
            association = matrix(dest/"association_callable.tsv", samples)
            report = dict(schema="dbg-family-1", map_id=map_id, samples=len(samples),
                          policy="external_eligibility" if evidence else "all_known_regions_callable",
                          eligibility_sha256=evidence, maf=args.maf, min_call_rate=args.min_call_rate,
                          calls=stage["totals"], unmatched_cds=stage["skipped"], analysis=counts,
                          regional_support=support(calls, masks, args.maf, len(samples)),
                          family_observation_support=support(family_calls, family_masks, args.maf, len(samples)),
                          family_association_support=support(family_calls, association, args.maf, len(samples)),
                          calls_alignment_seconds=stage["seconds"], analysis_seconds=perf_counter()-start)
            (out/"summary.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf8")
            state.publish("family_analysis", key, out)
    if args.compact or old.get("packed"):
        compact_alignments(state)
    print("Family calls:", dest/"carriage_states.tsv")
    print("Family comparison:", dest/"summary.json")
