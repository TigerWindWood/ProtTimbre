"""Check the single-file FASTA summary with synthetic input and mocked model interfaces."""

import io
import json
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

import test_suite
from test_suite import EX, table

from prottimbre.cli import main

BOTH = ("--config", EX / "models.json", "--host", "ecoli", "--growth-c", "25", "--mode", "Both")
SEQ = "ACDEFGHIKLMNPQRSTVWY"


class Table(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.fasta = self.root / "input.fa"
        self.fasta.write_text(f">sample\n{SEQ}\n")
        self.out = self.root / "result.tsv"

    def run_table(self, *extra, code=0, dest=None):
        args = ["table", "--fasta", self.fasta, "-o", dest or self.out, *extra]
        log = io.StringIO()
        with redirect_stdout(log), redirect_stderr(log):
            result = main(list(map(str, args)))
        self.assertEqual(result, code, log.getvalue())
        self.log = log.getvalue()
        expected = {self.fasta} if code == 1 or "--dry-run" in extra else {self.fasta, self.out}
        self.assertEqual(set(self.root.iterdir()), expected)
        if self.out in expected:
            return table(self.out)

    def test_single_table_retains_duplicates_zeros_and_missing_values(self):
        self.fasta.write_text(f">first\n{SEQ}\n>zero\nDEDEDE\n>dup\n{SEQ}\n>unknown\nAAXAA\n")
        rows = self.run_table("--only", "descriptors", "--ph", "6.5")
        self.assertEqual([r["job"] for r in rows], ["first", "zero", "dup", "unknown"])
        first, zero, dup, unknown = rows
        self.assertEqual(first["length"], "20")
        self.assertEqual(float(first["charge_pH"]), 6.5)
        self.assertEqual(first["charge"], dup["charge"])
        self.assertAlmostEqual(float(first["GRAVY"]), -0.49)
        self.assertAlmostEqual(float(first["MW_Da"]), 2395.7134, places=3)
        self.assertTrue(first["pI"])
        keys = ("KR_count", "DE_count", "Cys_count", "Tyr_count", "Trp_count")
        self.assertEqual([int(first[k]) for k in keys], [2, 2, 1, 1, 1])
        self.assertEqual(float(first["epsilon280_reduced"]), 6990)
        absorbance = "A280_1mg_mL_1cm"
        self.assertAlmostEqual(float(first[absorbance]), 6990 / 2395.7134, places=4)
        self.assertEqual(float(zero[absorbance]), 0)
        self.assertEqual(unknown[absorbance], "")
        self.assertTrue(unknown["issues"])
        for key in ("Na4vSS", "nHS", "copies", "solubility", "usability", "Tm_Cell_C"):
            self.assertEqual(first[key], "")

    def test_input_collision(self):
        original = self.fasta.read_bytes()
        self.run_table(dest=self.fasta, code=1)
        self.assertEqual(self.fasta.read_bytes(), original)
        self.run_table("--cache", self.out, code=1)
        self.run_table("--cache", self.fasta, code=1)

    def test_private_paths_are_not_exported(self):
        for label in [self.root.as_posix(), "~/input", "../input", ".\\input"]:
            self.fasta.write_text(f">{label}\n{SEQ}\n")
            self.run_table(code=1)

    def test_mode_override_and_shared_cache(self):
        self.fail_cell = False
        self.fasta.write_text(f">one\n{SEQ}\n>two\n{SEQ}\n")
        with tempfile.TemporaryDirectory() as directory:
            metadata = Path(directory) / "metadata.tsv"
            metadata.write_text("job\tchain\tmode\ntwo\tA\tCell\n")
            opts = (*BOTH, "--metadata", metadata, "--cache", Path(directory) / "cache.sqlite")
            with patch("prottimbre.adapters.external", side_effect=self.simulate):
                first, second = self.run_table(*opts, "--require-all")
            self.assertEqual(first["mode"], "Both")
            self.assertEqual(second["mode"], "Cell")
            self.assertEqual(second["Tm_Lysate_C"], "")
            self.assertEqual(first["Tm_Cell_C"], second["Tm_Cell_C"])
            original = self.out.read_bytes()
            self.assertNotIn(directory.encode(), original)
            self.out.unlink()
            with patch("prottimbre.engine.invoke", side_effect=AssertionError):
                self.run_table(*opts, "--require-all")
            self.assertEqual(self.out.read_bytes(), original)

    def test_dry_run_never_invokes_models(self):
        self.fasta.write_text(f">A:123\n{SEQ}\n")
        with patch("prottimbre.engine.invoke", side_effect=AssertionError):
            self.run_table(*BOTH, "--dry-run")
        self.assertIn("Records=1", self.log)
        self.assertIn("Eligible endpoints 6/6", self.log)
        self.assertIn("deepstabp: 2/2 eligible, requests=2", self.log)

    def test_require_all_keeps_partial_table(self):
        row = self.run_table("--require-all", code=3)[0]
        self.assertTrue(row["Na4vSS"])
        self.assertEqual(row["Tm_Lysate_C"], "")
        self.assertTrue(row["issues"])

    def simulate(self, cmd, cwd, log):
        if "-c" not in cmd:
            return test_suite.Pipeline.synthetic_external(cmd, cwd, log)
        request = json.loads(Path(cmd[-2]).read_text())
        self.assertEqual(request["growth_temp"], 25)
        self.assertEqual(len(request["fasta"]), 1)
        mode = request["mt_mode"]
        if mode == "Cell" and self.fail_cell:
            raise OSError("synthetic failure")
        tm = {"Cell": 49, "Lysate": 42}[mode]
        result = [{"Protein": row["header"], "Tm": tm} for row in request["fasta"]]
        Path(cmd[-1]).write_text(json.dumps(result))

    def test_both_modes_share_other_predictions(self):
        self.fail_cell = False
        self.fasta.write_text(f">sample\n{SEQ}\n>dup\n{SEQ}\n")
        with patch("prottimbre.adapters.external", side_effect=self.simulate) as external:
            rows = self.run_table(*BOTH, "--require-all")
        self.assertEqual(external.call_count, 4)
        self.assertEqual(len(rows), 2)
        for row in rows:
            self.assertEqual(float(row["Tm_Lysate_C"]), 42)
            self.assertEqual(float(row["Tm_Cell_C"]), 49)
            self.assertEqual(float(row["solubility"]), 0.7)
            self.assertEqual(float(row["usability"]), 0.2)
            self.assertEqual(int(row["copies"]), 1)

    def test_one_failed_mode_does_not_erase_other_values(self):
        self.fail_cell = True
        with patch("prottimbre.adapters.external", side_effect=self.simulate):
            row = self.run_table(*BOTH, "--require-all", code=2)[0]
        self.assertEqual(row["Tm_Cell_C"], "")
        self.assertEqual(float(row["Tm_Lysate_C"]), 42)
        self.assertEqual(float(row["solubility"]), 0.7)
        self.assertTrue(row["issues"])
