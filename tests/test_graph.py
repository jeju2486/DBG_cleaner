"""Exercise the public build path against independently specified expected observations."""
import csv
import gzip
import json
import tempfile
import unittest
from collections import Counter
from pathlib import Path

from dbg_cleaner.__main__ import run
from dbg_cleaner.graph import assign
from dbg_cleaner.inputs import manifest, rc
from dbg_cleaner.layout import backbone
from dbg_cleaner.reference import project
from dbg_cleaner.runner import prepare
from dbg_cleaner.synthetic import generate, RELOCATIONS


class Synthetic(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.data = self.root / "input"
        generate(self.data)
        self.pan = self.data / "panaroo"
        self.out = self.root / "result"

    def build(self, positions=None, units="graph.unitigs"):
        run(self.data / "manifest.tsv", self.pan, self.out, self.data / units, positions)
        self.graph = json.loads((self.out / "graph.json").read_text(encoding="utf8"))
        self.paths = {(p["sample"], p["contig"]): p for p in self.graph["paths"]}
        self.ids = {v["family"]: k for k, v in self.graph["loci"].items() if v["family"] != "F"}

    def rows(self, name):
        with (self.out / (name + ".tsv")).open(encoding="utf8", newline="") as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    def test_parallel_matches_serial_and_writes_cohort_preview(self):
        self.build()
        other = self.root / "parallel"
        html = self.root / "overview.html"
        summary = run(self.data / "manifest.tsv", self.pan, other, self.data / "graph.unitigs",
                      threads=2, overview=html)
        self.assertEqual(summary["sample_workers"], 2)
        for path in self.out.iterdir():
            if path.name != "summary.json":
                self.assertEqual(path.read_bytes(), (other / path.name).read_bytes(), path.name)
        self.assertIn("overview_data", html.read_text(encoding="utf8"))
        data = self.root / "overview_data"
        self.assertFalse(list(data.glob("s*.js")))
        self.assertNotIn("Contig paths", html.read_text(encoding="utf8"))
        self.assertEqual(len(list(data.glob("l*.js"))), summary["loci"])

    def test_parallel_check_reports_invalid_samples(self):
        for sample in ("insert", "bypass"):
            (self.data / (sample + ".fa")).write_text(">wrong\nACGT\n")
        with self.assertRaisesRegex(ValueError, "2 samples failed"):
            prepare(self.pan, None, None, None, None, self.data / "manifest.tsv",
                    None, None, None, threads=2)

    def matrix(self, name):
        result = {}
        for row in self.rows(name):
            key = row.pop("id")
            self.assertEqual(list(row), self.graph["samples"])
            self.assertLessEqual(set(row.values()), {"0", "1"})
            result[key] = {s for s, value in row.items() if value == "1"}
        return result

    def test_every_directed_occurrence_and_edge(self):
        self.build()
        # Order in assembly coordinates. The sole closing pair is E -> A in circle.
        truth = {
            ("insert", "ctg1"): "A X B F1 C D F2 E",
            ("bypass", "ctg1"): "A B F1 C D E",
            ("break", "ctg1"): "A",
            ("break", "ctg2"): "B F1 C D F2 E",
            ("reverse", "ctg1"): "E F2 D C F1 B X A",
            ("circle", "ctg1"): "A X B F1 C D F2 E",
            ("unknown", "ctg1"): "A ? B F1 C D F2 E",
            ("unknown", "ctg2"): "?",
        }
        self.assertEqual(truth.keys(), self.paths.keys())
        first = self.paths["insert", "ctg1"]["occurrences"]
        self.ids.update(F1=first[3]["locus"], F2=first[6]["locus"])
        self.assertEqual(len(set(self.ids.values())), 8)
        self.assertEqual(first[3]["sequence"], first[6]["sequence"])
        self.assertNotEqual(first[3]["allele"], first[6]["allele"])
        expected, owners = {}, {}
        for (s, c), labels in truth.items():
            path = self.paths[s, c]
            genes = path["occurrences"]
            names = labels.split()
            self.assertEqual([g["locus"] for g in genes], [self.ids.get(x) for x in names])
            self.assertEqual({g["strand"] for g in genes}, {"-" if s == "reverse" else "+"})
            self.assertEqual(path["circular"], s == "circle")
            n = len(names)
            self.assertEqual(len(path["steps"]), n - 1 + int(s == "circle"))
            for i, step in enumerate(path["steps"]):
                j = (i + 1) % n
                pair = (genes[i]["id"], genes[j]["id"])
                self.assertEqual((step["left"], step["right"]), pair)
                self.assertEqual(step["origin"], j == 0)
                a, b = names[i], names[j]
                if "?" in (a, b):
                    self.assertIsNone(step["edge"])
                    continue
                if s == "reverse":
                    a, b = b, a
                expected[pair] = sorted([[self.ids[a], 3], [self.ids[b], 5]])
                owners[pair] = s
                self.assertIn(list(pair), self.graph["edges"][step["edge"]]["support"])
        actual = Counter()
        for e in self.graph["edges"].values():
            self.assertTrue(e["support"])
            for pair in map(tuple, e["support"]):
                self.assertEqual(e["ends"], expected[pair])
                actual[pair] += 1
            self.assertEqual(e["samples"], sorted({owners[tuple(p)] for p in e["support"]}))
            self.assertEqual(e["n_samples"], len(e["samples"]))
        self.assertEqual(actual, Counter(expected.keys()))
        self.assertEqual((len(actual), len(self.graph["edges"])), (37, 10))
        self.assertEqual(len(self.paths["unknown", "ctg2"]["occurrences"][0]["candidates"]), 2)

    def test_embedded_assembly_and_explicit_override(self):
        gff = self.data / "insert.gff"
        dna = self.data / "insert.fa"
        with gff.open("a") as stream:
            stream.write("##FASTA\n" + dna.read_text())
        dna.write_text(">different_name\nACGT\n")
        args = (self.data, None, None, None)
        def prepare_inputs(override=None, output=None):
            prepare(self.pan, None, self.data, override, *args, output)

        prepare_inputs()
        with self.assertRaisesRegex(ValueError, "contig 'ctg1' missing.*different_name"):
            prepare_inputs(self.data)
        dna.write_text(">ctg1\nACGT\n")
        with self.assertRaisesRegex(ValueError, "outside 1..4"):
            prepare_inputs(self.data)
        auto = self.root / "auto.tsv"
        prepare_inputs(output=auto)
        self.assertEqual(manifest(auto)["insert"][:2], (gff, gff))
        summary = run(auto, self.pan, self.out, self.data / "graph.unitigs")
        self.assertTrue(summary["markers"])
        self.assertTrue(any(h["sample"] == "insert" for h in self.rows("hits")))

    def test_conditional_inputs(self):
        self.build()
        carriers, callable_at = self.matrix("carriage"), self.matrix("allele_callable")
        alleles = self.matrix("alleles")
        all_samples = set(self.graph["samples"])
        b, x, e = (self.ids[f] for f in "BXE")
        self.assertEqual(carriers[b], all_samples)
        self.assertEqual(carriers[x], {"insert", "reverse", "circle"})
        self.assertEqual(carriers[e], all_samples)
        self.assertEqual(callable_at[e], all_samples - {"unknown"})
        for locus in (x, b):
            sets = [alleles[k] for k, v in self.graph["alleles"].items() if v["locus"] == locus]
            self.assertEqual(len(sets), 2)
            self.assertFalse(sets[0] & sets[1])
            self.assertEqual(sets[0] | sets[1], carriers[locus])
        for name in ("alleles", "markers"):
            for key, positives in self.matrix(name).items():
                self.assertLessEqual(positives, carriers[self.graph[name][key]["locus"]])
        self.assertEqual(self.matrix("intervals").keys(), self.graph["intervals"].keys())
        on_cd = [step["interval"] for p in self.paths.values() for step in p["steps"]
                 if step["gap"] == 5]
        self.assertEqual(sorted(Counter(on_cd).values()), [1, 5])
        self.assertEqual({self.graph["sequences"][v["sequence"]] for v in self.graph["alleles"].values()
                          if v["locus"] == b}, {"ATGGCTCAGTAA", "ATGGCCCAGTAA"})

    def test_markers_and_origin(self):
        with gzip.open(self.data / "units.tsv.gz", "wt") as stream:
            stream.write("unitig\tsequence\n" + (self.data / "graph.unitigs").read_text())
            stream.write("dup TCGAAG\nwrap TGACCCCATG\n")
        self.build(units="units.tsv.gz")
        hits = self.rows("hits")
        self.assertEqual([(h["sample"], h["origin"]) for h in hits if h["unitig"] == "wrap"],
                         [("circle", "1")])
        self.assertEqual({h["status"] for h in hits if h["unitig"] == "509"}, {"boundary_or_overlap"})
        self.assertEqual({h["status"] for h in hits if h["unitig"] == "610"}, {"interval"})
        links = list(self.graph["markers"].values())
        self.assertEqual([len(m["alleles"]) for m in links if m["unitig"] == "103"], [2])
        for uid in ("dup", "cf.407"):
            self.assertEqual(sum(m["unitig"] == uid for m in links), 2)
            self.assertTrue(any(h["unitig"] == uid and h["status"] == "unresolved"
                                and not h["marker"] for h in hits))
        self.assertTrue(any(h["strand"] == "-" and h["sample"] == "reverse" for h in hits))
        self.assertEqual(self.matrix("marker_callable").keys(), self.graph["markers"].keys())

    def test_cds_across_origin(self):
        # Rotate through A, retaining its original allele and the gap to X.
        assembly = self.data / "circle.fa"
        dna = assembly.read_text().splitlines()[1]
        assembly.write_text(">ctg1\n" + dna[8:] + dna[:8] + "\n")
        gff = self.data / "circle.gff"
        lines = [f"ctg1\tsim\tregion\t1\t{len(dna)}\t.\t.\t.\tIs_circular=true"]
        for line in gff.read_text().splitlines()[1:]:
            row = line.split("\t")
            offset = len(dna)-8 if int(row[3]) <= 8 else -8
            row[3:5] = [str(int(x)+offset) for x in row[3:5]]
            lines.append("\t".join(row))
        gff.write_text("##gff-version 3\n" + "\n".join(lines) + "\n")
        output = self.root / "auto.tsv"
        args = (self.pan, None, self.data, self.data, None, None, None, None)
        with self.assertRaisesRegex(ValueError, "outside"):
            prepare(*args, None)
        prepare(*args, output, validate=True, prokka=True)
        self.assertEqual(manifest(output)["circle"][2], {"ctg1"})
        self.build()
        path = self.paths["circle", "ctg1"]
        last = path["occurrences"][-1]
        self.assertEqual(last["end"], len(dna)+6)
        self.assertEqual(self.graph["sequences"][last["sequence"]], dna[2:14])
        self.assertEqual(self.graph["sequences"][path["steps"][-1]["sequence"]], "CC")
        self.assertEqual(last["allele"], self.paths["insert", "ctg1"]["occurrences"][0]["allele"])

    def test_unplaced_membership_and_partial(self):
        with (self.pan / "gene_presence_absence.csv").open("a") as stream:
            stream.write("Y,,,refound_1,,,,,\n")
        path = self.data / "bypass.gff"
        path.write_text(path.read_text().replace("ID=cds_1_1", "ID=cds_1_1;partial=10"))
        self.build()
        self.assertEqual(self.graph["unplaced"][0]["token"], "refound_1")
        self.assertTrue(all(not step["edge"] for step in self.paths["insert", "ctg1"]["steps"]))
        self.assertIn("bypass", self.matrix("carriage")[self.ids["B"]])
        self.assertNotIn("bypass", self.matrix("allele_callable")[self.ids["B"]])
        with self.assertRaises(FileExistsError):
            self.build()

    def test_local_break_recovery_and_sibling_mask(self):
        from dbg_cleaner.carriage import audit
        self.data = self.root / "local"
        generate(self.data, {"first": ["A F B C F D"], "second": ["A F B C F D"],
                             "local": ["A F B E C F D"], "reverse": ["A F B C F D"],
                             "tandem": ["A F F B C F D"]})
        self.pan = self.data / "panaroo"
        gff = self.data / "local.gff"
        gff.write_text("".join(line for line in gff.read_text().splitlines(True)
                               if "ID=cds_1_3" not in line))
        with (self.pan / "gene_presence_absence.csv").open("a") as stream:
            stream.write("Y,,,,,,missing,missing\n")
        self.out = self.root / "graph"
        self.build()
        local = self.paths["local","ctg1"]
        self.assertEqual([bool(step["edge"]) for step in local["steps"]],
                         [True, True, False, True, True])
        a, b = [g["locus"] for g in local["occurrences"] if g["family"] == "F"]
        reverse = self.paths["reverse","ctg1"]
        self.assertEqual([g["locus"] for g in reverse["occurrences"] if g["family"] == "F"], [b,a])
        self.assertFalse(any(step["edge"] for step in reverse["steps"]))
        self.assertIn("tandem", self.matrix("allele_callable")[b])
        out = self.root / "audit"
        out.mkdir()
        result, _, _ = audit(self.root, out)
        self.assertEqual(result["carriage_sensitivity"]["scoped_copies"], 2)
        with (out / "carriage_states.tsv").open() as f:
            states = {r["id"]: r["tandem"] for r in csv.DictReader(f, delimiter="\t")}
        self.assertEqual((states[a], states[b]), ("NA", "1"))

    def test_reviewed_multicopy_and_unassigned(self):
        positions = self.data / "positions.tsv"
        positions.write_text("sample\tfeature\tposition\ninsert\tcds_1_3\tP\ninsert\tcds_1_6\tP\n")
        self.build(positions)
        locus = next(k for k, v in self.graph["loci"].items() if v["family"] == "F")
        self.assertEqual(self.graph["loci"][locus]["copies"], {"insert": 2})
        self.assertEqual(self.matrix("carriage")[locus], {"insert"})
        self.assertFalse(self.matrix("allele_callable")[locus])
        self.assertEqual([self.matrix("markers")[k] for k, v in self.graph["markers"].items()
                          if v["unitig"] == "cf.407"], [{"insert"}])

    def test_repeat_without_anchors_preserves_zero_calls(self):
        # Make the isolated, ambiguous F the only assigned-family F detection in unknown.
        path = self.pan / "gene_presence_absence.csv"
        rows = list(csv.reader(path.read_text().splitlines()))
        next(row for row in rows if row[0] == "F")[-1] = "cds_2_0"
        with path.open("w", newline="") as stream:
            csv.writer(stream).writerows(rows)
        self.build()
        repeats = {k for k, v in self.graph["loci"].items() if v["family"] == "F"}
        self.assertEqual(len(repeats), 2)
        for key in repeats:
            self.assertNotIn("unknown", self.matrix("carriage")[key])
        for key, marker in self.graph["markers"].items():
            if marker["locus"] in repeats:
                self.assertNotIn("unknown", self.matrix("markers")[key])
        uncertain = [r for r in self.rows("uncertainty") if r["reason"] == "unresolved_position"]
        self.assertEqual(set(uncertain[0]["candidates"].split(",")), repeats)

    def test_explicit_gap_and_overlapping_genes(self):
        path = self.data / "insert.gff"
        with path.open("a") as stream:
            stream.write("ctg1\tsim\tassembly_gap\t15\t16\t.\t.\t.\tID=gap1\n")
        path = self.data / "bypass.gff"
        text = path.read_text().replace("CDS\t17\t28", "CDS\t14\t28")
        path.write_text(text.replace("CDS\t31\t42", "CDS\t29\t42"))
        self.build()
        self.assertFalse(any(step["edge"] for step in self.paths["insert", "ctg1"]["steps"][:2]))
        steps = self.paths["bypass", "ctg1"]["steps"]
        self.assertEqual([step["kind"] for step in steps[:2]], ["overlap", "abutting"])
        self.assertFalse(any(step["interval"] for step in steps[:2]))

    def test_two_pass_relocation(self):
        self.data = self.root / "relocations"
        generate(self.data, RELOCATIONS)
        self.pan = self.data / "panaroo"
        self.build()
        audit = self.graph["anchoring"]
        self.assertEqual([sorted(r["demoted"]) for r in audit["rounds"]], [["X"], ["F"], []])
        self.assertEqual(audit["retained"], list("ABCDE"))
        view = backbone(self.graph)
        self.assertEqual(view, backbone(dict(self.graph, paths=self.graph["paths"][::-1],
                                             samples=self.graph["samples"][::-1])))
        self.assertEqual(len(view["arcs"]), 1)
        self.assertEqual(len(view["positions"]), 10)
        # 12 bp genes with 2 bp (A-B) and 5 bp (C-D) gaps. Alternative
        # insertions between B and C contribute their median span only once.
        centres = [view["positions"][self.ids[f]]["centre"] for f in "ABCDE"]
        self.assertEqual(centres, [6, 20, 48, 65, 79])
        self.assertEqual(view["widths"], [85])
        # Rotate a reversed chromosome through A. Shared F/X sequences
        # identify no individual copy, but their two flanks locate them.
        dna = rc((self.data / "first.fa").read_text().splitlines()[1])
        ref = project(self.graph, view, ("toy", dna[-7:] + dna[:-7]))
        a = ref["positions"][self.ids["A"]]
        self.assertEqual((a["start"], a["end"], a["strand"]), (97, 5, "-"))
        self.assertEqual(Counter(p["method"] for p in ref["positions"].values()),
                         {"exact": 5, "between": 5})
        self.assertEqual(len(view["links"]), 4)  # no artificial end-to-start link
        self.assertTrue(any(len(path) == 2 and support == 2
                            for a, b, path, support in view["routes"]))
        calls = self.matrix("carriage")
        for family, expected in {
            "F": [{"first", "second"}, {"third", "reverse"}],
            "X": [{"first"}, {"second"}, {"third", "reverse"}],
        }.items():
            self.assertEqual(self.matrix("family_carriage")[family], set(RELOCATIONS))
            self.assertCountEqual([calls[k] for k, v in self.graph["loci"].items()
                                   if v["family"] == family], expected)
        self.assertTrue(all(not g["locus"] for g in self.paths["fragment", "ctg2"]["occurrences"]))
        # The projected D-E junction never licenses a physical D-E link in first.
        first = self.paths["first", "ctg1"]
        self.assertEqual(len(first["steps"]), 6)
        self.assertTrue(all(s["edge"] for s in first["steps"]))
        self.assertFalse(any("first" in e["samples"] and
                             {self.graph["loci"][k]["family"] for k, _ in e["ends"]} == {"D","E"}
                             for e in self.graph["edges"].values()))

    def test_reviewed_cassette_anchors(self):
        def paths():
            return [dict(sample=i, circular=False, unplaced=[], occurrences=[
                dict(family=f, feature=f, strand="+", flags=[], locus=None) for f in seq])
                for i, seq in enumerate(("AXFYBCD", "ABCXFYD"))]
        auto = assign(paths(), {})
        self.assertEqual(len(auto), 7)
        reviewed = assign(paths(), {}, allowed=set("ABCD"))
        for f in "XFY":
            self.assertEqual(sum(v["family"] == f for v in reviewed.values()), 2)

    def test_consensus_expansion_and_uncertain_copies(self):
        self.data = self.root / "expand"
        generate(self.data, {"forward": ["A F X F B"], "reverse": ["A F X F B"],
                             "extra": ["A F X F B", "X"], "tandem": ["A X X B"]})
        self.pan = self.data / "panaroo"
        self.build()
        audit = self.graph["anchoring"]["expansion"]
        self.assertEqual([sorted(r["family"] for r in wave.values())
                          for wave in audit["rounds"]], [["X"], ["F", "F"]])
        self.assertEqual(audit["assigned"], 9)
        forward = [g["locus"] for g in self.paths["forward", "ctg1"]["occurrences"]]
        self.assertNotEqual(forward[1], forward[3])
        self.assertEqual(forward, [g["locus"] for g in reversed(self.paths["reverse", "ctg1"]["occurrences"])])
        self.assertEqual(self.matrix("carriage")[forward[2]], {"forward", "reverse", "extra"})
        self.assertEqual(self.matrix("allele_callable")[forward[2]], {"forward", "reverse"})
        self.assertIsNone(self.paths["extra", "ctg2"]["occurrences"][0]["locus"])
        for g in self.paths["tandem", "ctg1"]["occurrences"][1:3]:
            self.assertIsNone(g["locus"])
            self.assertEqual(g["consensus_status"], "competing_copies")

    def test_repeat_insertion_and_competing_ends(self):
        def path(sample, families):
            return dict(sample=sample, circular=False, unplaced=[], occurrences=[
                dict(family=x, strand="+", feature=str(i), locus=None, flags=[])
                for i, x in enumerate(families)])
        paths = [path("s1", "AFBCFD"), path("s2", "AXFBCFD"), path("s3", "AFD")]
        assign(paths, {})
        a, b, c = [p["occurrences"] for p in paths]
        self.assertTrue(a[1]["locus"])
        self.assertEqual(a[1]["locus"], b[2]["locus"])
        self.assertNotEqual(a[1]["locus"], b[5]["locus"])
        self.assertIsNone(c[1]["locus"])
        self.assertCountEqual(c[1]["candidates"], [a[1]["locus"], a[4]["locus"]])
