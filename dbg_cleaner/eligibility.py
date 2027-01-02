"""Exploratory family association masks. No changes to production calls."""
from contextlib import ExitStack
import csv
import hashlib
import json
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory
from zipfile import Path as ZipPath, ZipFile

from .carriage import matrix, rows, save
from .family import support
from .rerun import Run, signature


FOLDS = 5
MIN_INTACT = 20
MAX_CONFLICT = 0.05
MIN_SPAN = 0.95
MAX_BREAK = 0.05


def strata(qc):
    groups = [[] for _ in range(FOLDS)]
    for i, row in enumerate(qc):
        token = hashlib.sha256(row["sample"].encode()).digest()
        groups[int.from_bytes(token[:8], "big") % FOLDS].append(i)
    for fold, test in enumerate(groups):
        if not test:
            continue
        held = sum(1 << i for i in test)
        spans = [int(r["graph_bp"]) for i, r in enumerate(qc) if not held >> i & 1]
        # No training genomes means no estimated calls.
        typical = median(spans) if spans else None
        for i in test:
            row = qc[i]
            bp = int(row["graph_bp"])
            row.update(fold=fold, training_median_bp=typical,
                       span_pass=int(bool(typical and bp >= MIN_SPAN * typical)))
        yield fold, held, test


def estimate(item, qc, folds, positive, conflict, emit):
    lengths = sorted((len(seq.replace("-", "")), i)
                     for seq, members in zip(item["rows"], item["members"]) for i in members)
    mask = 0
    for fold, held, test in folds:
        train = [n for n, i in lengths if not held >> i & 1]
        detected = ((positive | conflict) & ~held).bit_count()
        conflicts = (conflict & ~held).bit_count()
        # Nearest-rank 95th percentile of intact single-copy CDS lengths.
        length = train[-1 - len(train)//20] if train else None
        passed = len(train) >= MIN_INTACT and conflicts <= MAX_CONFLICT * detected
        emit([item["locus"], fold, len(train), detected, conflicts, length, int(passed)])
        if not passed:
            continue
        for i in test:
            row = qc[i]
            # Union bound under uniform placement of breaks, not a probability
            # of detection. A path end is counted even for circular paths.
            risk = int(row["graph_paths"]) * (length - 1) / int(row["graph_bp"])
            if row["span_pass"] and risk <= MAX_BREAK:
                mask |= 1 << i
    # Veto conflicting evidence symmetrically, even if another copy is intact.
    return mask & ~conflict


def compare(root, args):
    state = Run(root, args.species)
    key = signature(state.stages["family_analysis"]["key"], sources=["eligibility.py", "family.py"])
    print("Experimental eligibility (uncalibrated):", root/"experimental/summary.json")
    if state.matches("experimental", key):
        return
    qc = list(rows(root/"sample_qc.tsv"))
    samples = [r["sample"] for r in qc]
    n = len(samples)
    folds = list(strata(qc))
    calls = matrix(root/"carriage.tsv", samples)
    conflict = matrix(root/"uncertain.tsv", samples)
    baseline = matrix(root/"association_callable.tsv", samples)
    summary = json.loads((root/"summary.json").read_bytes())
    masks = {}
    with TemporaryDirectory(dir=root) as tmp:
        out = Path(tmp)/"experimental"
        out.mkdir()
        save(out/"samples.tsv", qc)
        with ExitStack() as stack:
            def writer(name, header):
                f = stack.enter_context((out/name).open("x", encoding="utf8", newline=""))
                put = csv.writer(f, delimiter="\t", lineterminator="\n").writerow
                put(header)
                return put

            emit = writer("evidence.tsv", ["id", "fold", "train_intact", "train_evidence",
                                           "train_conflicts", "p95_bp", "family_pass"])
            put = writer("association_callable.tsv", ["id", *samples])
            states = writer("carriage_states.tsv", ["id", *samples])
            cache = root/"alignments"
            if state.stages["families"].get("packed"):
                cache = ZipPath(stack.enter_context(ZipFile(root/"alignments.zip")))/"alignments"
            for k, positive in calls.items():
                item = json.loads((cache/(k+".json")).read_bytes())
                masks[k] = estimate(item, qc, folds, positive, conflict[k], emit)
                bits = format(masks[k], f"0{n}b")[::-1]
                put([k, *bits])
                states([k, *("1" if positive >> i & 1 else "0" if b == "1" else "NA"
                              for i, b in enumerate(bits))])

        def counts(valid):
            report = support(calls, valid, args.maf, n)
            yes = sum((valid[k] & v).bit_count() for k, v in calls.items())
            return dict(report, positive=yes, inferred_absent=report["callable"] - yes)

        report = dict(schema="dbg-experimental-1", calibrated=False, map_id=summary["map_id"],
                      samples=n, maf=args.maf, folds=FOLDS, min_intact=MIN_INTACT,
                      max_conflict=MAX_CONFLICT, min_span_ratio=MIN_SPAN, max_break=MAX_BREAK,
                      conservative=counts(baseline), experimental=counts(masks),
                      newly_inferred_absent=sum((masks[k] & ~(v | baseline[k])).bit_count()
                                                for k, v in calls.items()))
        (out/"summary.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf8")
        state.publish("experimental", key, Path(tmp))
