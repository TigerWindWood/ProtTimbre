"""Optional table columns, tested on artificial sequences without model weights."""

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
from prottimbre.common import digest
from prottimbre.solubility_classic import _query_sol

A, G = "A" * 24, "G" * 24
MODEL = dict(version="one", assets="./assets", python="./env/bin/python", device="cuda")
EXTRA = {
    "wh_margin": {},
    "oracle_sol": dict(MODEL, backbone="./esm.pt"),
    "plm_sol": dict(MODEL, backbone="./protT5"),
}


class SolubilityColumns(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.fasta = self.root / "artificial.fa"
        self.fasta.write_text(f">one\n{A}\n>two\n{G}\n>again\n{A}\n")
        self.bad = None
        self.calls = []

    def run_table(self, config, *args, code=0):
        out = self.root / f"result{len(list(self.root.glob('result*.tsv')))}.tsv"
        cmd = ["table", "--fasta", self.fasta, "--host", "ecoli", "-o", out, *args]
        if config is not None:
            path = self.root / "extra.json"
            path.write_text(json.dumps(config))
            cmd.extend(["--solubility-config", path])
        log = io.StringIO()
        with (
            redirect_stdout(log),
            redirect_stderr(log),
            patch("prottimbre.adapters.external", side_effect=self.worker),
        ):
            result = main(list(map(str, cmd)))
        self.assertEqual(result, code, log.getvalue())
        return table(out)

    def worker(self, cmd, cwd, log):
        if "--fasta" not in cmd:
            return test_suite.Pipeline.synthetic_external(cmd, cwd, log)
        model = "oracle" if "oracle" in cmd else "plm"
        self.assertIn(model, cmd)
        self.calls.append(model)
        lines = Path(cmd[cmd.index("--fasta") + 1]).read_text().splitlines()
        pairs = list(zip(lines[::2], lines[1::2], strict=True))
        self.assertCountEqual(pairs, [(">" + digest(s), s) for s in (A, G)])
        scores = {A: 0, G: 0.4} if model == "oracle" else {A: 0.7, G: 1}
        rows = [f"{key[1:]}\t{scores[s]}\n" for key, s in reversed(pairs)]
        if model == "oracle" and self.bad:
            if self.bad == "unknown":
                rows[0] = f"{digest('unused')}\t0.5\n"
            elif self.bad == "missing":
                rows.pop()
            elif self.bad == "duplicate":
                rows[1] = rows[0]
            elif self.bad == "failed":
                raise OSError("synthetic worker failure")
            else:
                rows[0] = f"{pairs[-1][0][1:]}\t{self.bad}\n"
        Path(cmd[cmd.index("--output") + 1]).write_text("id\tscore\n" + "".join(rows))

    def test_optional_columns_and_signed_margins(self):
        old = self.run_table(None)[0]
        self.assertTrue(set(old).isdisjoint({*EXTRA, "protein_sol"}))
        one, two, again = self.run_table({"wh_margin": {}})
        self.assertAlmostEqual(float(one["wh_margin"]), 2.5968)
        self.assertAlmostEqual(float(two["wh_margin"]), -12.8332)
        self.assertEqual(one["wh_margin"], again["wh_margin"])

    def test_protein_sol_uses_scaled_value_and_checks_identifiers(self):
        report = self.root / "prediction.txt"
        names = {">row0": digest(A), ">row1": digest(G)}
        output = (
            "SEQUENCE PREDICTIONS, >row1, 106.197, 0.935, 0.446, 7.20\n"
            "SEQUENCE PREDICTIONS, >row0, 5.208, 0.000, 0.446, 6.30\n"
        )
        report.write_text(output)
        self.assertEqual(_query_sol(report, names), {digest(A): 0, digest(G): 0.935})
        for bad in (output.replace("0.935", "1.1"), output.replace("row0", "row1")):
            report.write_text(bad)
            with self.assertRaises(ValueError):
                _query_sol(report, names)

    def test_length_and_host_bounds(self):
        self.fasta.write_text(">short\nACDEFGHI\n")
        cfg = {**EXTRA, "protein_sol": {"archive": "./unused.zip"}}
        row = self.run_table(cfg, "--only", "descriptors", "--host", "other", code=0)[0]
        self.assertEqual(self.calls, [])
        self.assertIn("protein_sol=length_lt_21", row["issues"])
        self.assertIn("plm_sol=length_lt_9", row["issues"])
        self.assertIn("oracle_sol=needs_ecoli_host", row["issues"])
        self.assertNotIn("wh_margin=failed", row["issues"])
        self.assertFalse(row["wh_margin"])

    def test_plan_extra_predictions_in_both_modes(self):
        extra = self.root / "extra.json"
        extra.write_text(json.dumps(EXTRA))
        out = self.root / "plan.tsv"
        args = [
            "table",
            "--fasta",
            self.fasta,
            "--host",
            "ecoli",
            "-o",
            out,
            "--dry-run",
            "--config",
            EX / "models.json",
            "--growth-c",
            "25",
            "--mode",
            "Both",
            "--solubility-config",
            extra,
            "--require-all",
        ]
        log = io.StringIO()
        with (
            redirect_stdout(log),
            patch("prottimbre.engine.solve_tool", side_effect=AssertionError),
        ):
            self.assertEqual(main(list(map(str, args))), 0)
        self.assertIn("Eligible endpoints 27/27", log.getvalue())
        self.assertIn("oracle_sol: 3/3 eligible, requests=2", log.getvalue())
        self.assertFalse(out.exists())

    def test_untrusted_archive_cannot_run_or_hide_other_results(self):
        (self.root / "protein-sol.zip").write_bytes(b"untrusted fixture")
        config = {"protein_sol": {"archive": "./protein-sol.zip"}, "wh_margin": {}}
        with patch("prottimbre.solubility_classic.subprocess.run", side_effect=AssertionError):
            rows = self.run_table(config, code=2)
        for row in rows:
            self.assertEqual(row["protein_sol"], "")
            self.assertIn("protein_sol", row["issues"])
            self.assertTrue(row["wh_margin"])

    def test_both_modes_and_duplicates_share_one_worker_per_model(self):
        args = ("--config", EX / "models.json", "--growth-c", "25", "--mode", "Both")
        rows = self.run_table(EXTRA, *args)
        self.assertCountEqual(self.calls, ["oracle", "plm"])
        self.assertEqual([r["job"] for r in rows], ["one", "two", "again"])
        self.assertEqual([float(r["oracle_sol"]) for r in rows], [0, 0.4, 0])
        self.assertEqual([float(r["plm_sol"]) for r in rows], [0.7, 1, 0.7])
        for row in rows:
            self.assertEqual(float(row["solubility"]), 0.7)
            self.assertEqual(float(row["Tm_Lysate_C"]), 35)
            self.assertEqual(float(row["Tm_Cell_C"]), 35)

    def test_noncanonical_row_has_no_scores(self):
        self.fasta.write_text(self.fasta.read_text() + f">unknown\n{A}X\n")
        row = self.run_table(EXTRA)[-1]
        for name in EXTRA:
            self.assertEqual(row[name], "")
            self.assertIn(name, row["issues"])

    def test_bad_worker_does_not_contaminate_other_columns(self):
        for bad in ("unknown", "missing", "duplicate", "failed", "nan", "1.2"):
            with self.subTest(bad=bad):
                self.bad = bad
                rows = self.run_table(EXTRA, code=2)
                for row in rows:
                    self.assertEqual(row["oracle_sol"], "")
                    self.assertIn("oracle_sol", row["issues"])
                    self.assertTrue(row["wh_margin"])
                self.assertEqual([float(r["plm_sol"]) for r in rows], [0.7, 1, 0.7])
