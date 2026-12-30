"""Focused runner regression for compatibility, repair and cleanup."""
from contextlib import redirect_stdout
from io import StringIO
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from dbg_cleaner.runner import main
from dbg_cleaner.synthetic import generate, RELOCATIONS
from dbg_cleaner.variation import analyse


class Rerun(unittest.TestCase):
    def test_rare_snp_still_distinguishes_profiles(self):
        item = dict(locus="L", family="F", carriers=100, original=4,
                    rows=["AAA", "GAA", "AGA", "AGT"], ids=list("abcd"),
                    members=[range(50), range(50, 91), range(91, 96), range(96, 100)])
        tables = {k: [] for k in ("variants patterns pattern_masks pattern_sources profiles "
                                  "profile_masks profile_sources sensitivity locus_summary").split()}
        analyse(item, range(100), .05, 1, {k: v.append for k, v in tables.items()})
        self.assertEqual([r[8] for r in tables["variants"]], ["retained", "retained", "low_maf"])
        self.assertEqual({r[2]: (r[3], r[7]) for r in tables["profile_sources"]},
                         {"AAA": (50, "retained"), "GAA": (41, "retained"),
                          "AGA": (5, "retained"), "AGT": (4, "low_maf")})
        self.assertEqual(sorted(r.count("1") for r in tables["profiles"]), [5, 41, 50])
        self.assertTrue(all(r.count("1") == 100 for r in tables["profile_masks"]))

    def test_species_rerun(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            data = root / "input"
            generate(data, RELOCATIONS)
            out = root / "dbg_cleaner_output" / "toy"
            old = out / "20261229-120351-old" / "overview.html"
            old.parent.mkdir(parents=True)
            old.write_text("previous run")
            env = dict(ROOT=tmp, PANAROO=str(data / "panaroo"), GFF_DIR=str(data),
                       ASSEMBLIES=str(data), OUT="", MANIFEST="", ANCHORS="", POSITIONS="", THREADS="1")

            def execute(*options):
                log = StringIO()
                with patch.dict(os.environ, env), redirect_stdout(log), patch(
                        "sys.argv", ["dbg-cleaner-run", "toy", "all", *options]):
                    main()
                return log.getvalue()

            execute()
            graph = out / "graph" / "graph.json"
            analysis = out / "analysis" / "settings.json"
            keep = graph.with_name("notes.txt")
            keep.write_text("keep")
            self.assertIn("Reusing preview", execute("--re-run"))
            self.assertIn("Reusing alignments", execute("--re-run", "--maf", ".45"))
            self.assertEqual(json.loads(analysis.read_text())["counts"]["patterns"], 0)
            page = out / "overview.html"
            page.unlink()
            self.assertIn("Reusing analysis", execute("--re-run", "--maf", ".45"))
            self.assertTrue(page.exists())
            gff = data / "first.gff"
            gff.write_text(gff.read_text() + "# changed\n")
            self.assertIn("Building graph", execute("--re-run"))
            self.assertIn("Building graph", execute())
            self.assertTrue(graph.exists())
            self.assertTrue(gff.read_text().endswith("# changed\n"))
            self.assertEqual(keep.read_text(), "keep")
            self.assertEqual(old.read_text(), "previous run")
