"""Small end-to-end fixture. Only the external PPanGGOLiN commands are simulated."""
import csv
from contextlib import redirect_stdout
from io import StringIO
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from dbg_cleaner import ppanggolin
from dbg_cleaner.preview import panel_axis
from dbg_cleaner.synthetic import generate


class FixedMap(unittest.TestCase):
    def test_panel_offsets_across_origin_and_reversed_contig(self):
        def path(sample, order, starts, circular):
            return dict(sample=sample, length=1000, circular=circular, occurrences=[
                dict(family=f, locus=f, ordinal=i+1, start=s, end=s+19, kind="CDS", flags=[])
                for i, (f, s) in enumerate(zip(order, starts))])

        graph = dict(
            anchoring=dict(retained=["A", "B"]),
            map_axis=dict(sample="p", contig="c", length=1000,
                          positions={"A": [901, 920, "+"], "B": [101, 120, "+"]},
                          regions={"r": dict(left=901, right=101)}),
            paths=[path("p", "YBAX", [51, 101, 901, 951], True),
                   path("q", "BYXA", [1, 51, 151, 201], False)],
            loci={k: dict(method="regional", position="r", copies={"p": 1, "q": 1})
                  for k in "XY"})
        positions = panel_axis(graph)["positions"]
        self.assertEqual([positions[k]["centre"] for k in "XY"], [960, 60])
        self.assertEqual(positions["X"]["length"], 20)

    def test_reordered_insertion_duplicate_and_break(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            panel = {"p1": ["F A B X C D E U"], "p2": ["F A X B C D X E U"]}
            cohort = {"shared": panel["p1"], "other": panel["p2"], "reverse": panel["p1"],
                      "absent": ["F A B C D E U"], "fragment": ["F A", "X", "C D E U"],
                      "tandem": ["F A X X B C D E U"], "mismatch": ["F A B C D E U"]}
            generate(root/"panel", panel)
            generate(root/"query", cohort)
            calls = []

            def simulate(command, *options, **kwargs):
                if command == "--version":
                    return "ppanggolin 2.3.3"
                calls.append(command)
                out = Path(options[options.index("-o")+1])
                out.mkdir()
                if command == "panrgp":
                    (out/"pangenome.h5").write_bytes(b"fixture")
                    return
                self.assertIn("--table", options)
                training = command == "write_genomes"
                inputs = root/("panel" if training else "query")
                samples = panel if training else cohort
                if not training:
                    lines = Path(options[options.index("--anno")+1]).read_text().splitlines()
                    samples = {line.split("\t")[0]: cohort[line.split("\t")[0]] for line in lines}
                for name, contigs in samples.items():
                    directory = out/("table" if training else name)
                    directory.mkdir(exist_ok=True)
                    with (directory/f"{name}.tsv").open("w", newline="") as f:
                        emit = csv.writer(f, delimiter="\t").writerow
                        emit("gene contig start stop strand family nb_copy_in_genome partition RGP Spot".split())
                        for line in (inputs/f"{name}.gff").read_text().splitlines()[1:]:
                            ctg, _, _, a, b, _, strand, _, attr = line.split("\t")
                            _, i, j = attr.split("_")
                            family = contigs[int(i)-1].split()[int(j)]
                            emit([attr, ctg, a, b, strand, family, 0,
                                  "shell" if family == "X" else "persistent", "", ""])
                        if name == "mismatch":
                            emit(["extra", "ctg1", 30, 39, "+", "novel", 1, "cloud", "", ""])

            def run(collection, manifest, stage):
                argv = ["cmd", "toy", stage, "--collection", collection, "--threads", "1",
                        "--panel-manifest", str(root/"panel/manifest.tsv"), "--manifest", str(manifest)]
                with patch.dict(os.environ, ROOT=tmp), patch("sys.argv", argv), redirect_stdout(StringIO()), \
                     patch.object(ppanggolin.ppan_tool, "_run", simulate):
                    ppanggolin.main()
                return root/"dbg_ppanggolin_output/toy/v1"/collection

            source = root/"query/manifest.tsv"
            out = run("first", source, "all")
            self.assertTrue((out/"overview.html").exists())
            run("first", source, "all")
            self.assertEqual(calls, ["panrgp", "write_genomes", "projection"])
            with (out/"carriage/carriage_states.tsv").open() as f:
                states = {r["id"]: r for r in csv.DictReader(f, delimiter="\t")}
            graph = json.loads((out/"graph/graph.json").read_bytes())
            x = [k for k,v in graph["loci"].items() if v["family"] == "X"]
            self.assertEqual(len(x), 2)
            a,b = sorted(x, key=lambda k: states[k]["shared"], reverse=True)
            self.assertEqual([states[a][s] for s in cohort], ["1","1","1","0","NA","1","NA"])
            self.assertEqual([states[b][s] for s in cohort], ["0","1","0","0","NA","0","0"])
            self.assertIn("tandem", graph["loci"][a]["masked_carriers"])
            self.assertEqual(graph["loci"][a]["copies"]["tandem"], 2)
            reduced = root/"query/reduced.tsv"
            reduced.write_text("\n".join(source.read_text().splitlines()[:2]) + "\n")
            second = run("second", reduced, "project")
            again = json.loads((second/"graph/graph.json").read_bytes())
            self.assertEqual(again["loci"][a]["copies"], {"shared": 1})
            self.assertEqual(calls.count("panrgp"), 1)
