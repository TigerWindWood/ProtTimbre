"""Check partner quality during reporting, comparison and paired benchmarking."""

import io
import json
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

from test_structure import fixture, table

from prottimbre.cli import main
from prottimbre.reports import compare
from prottimbre.verify import check_results


class AssemblyQuality(unittest.TestCase):
    def setUp(self):
        root = tempfile.TemporaryDirectory()
        self.addCleanup(root.cleanup)
        self.root = Path(root.name)

    def execute(self, *args):
        log = io.StringIO()
        with redirect_stdout(log), redirect_stderr(log):
            code = main(list(map(str, args)))
        self.assertEqual(code, 0, log.getvalue())

    def test_unreported_partner_and_cached_assembly(self):
        pdb = self.root / "pair.pdb"
        out = self.root / "run"
        fixture(pdb, two=True)
        # Only B lacks a declared residue. A still has a measurable surface.
        lines = pdb.read_text().splitlines(keepends=True)
        pdb.write_text(
            "".join(line for line in lines if not line.startswith("ATOM") or line[21:26] != "B   3")
        )
        args = ["assess", "--structure", pdb, "-o", out]
        self.execute(*args, "--chain", "A")
        (selected,) = table(out / "properties.tsv")
        self.assertEqual(selected["structure_status"], "ok")
        self.assertEqual(selected["assembly_status"], "partial")
        self.assertNotEqual(selected["hotspot_sc_fraction"], "")
        self.assertEqual(check_results(out)["coverage"]["rows"], 1)
        self.execute(*args)
        a, b = table(out / "properties.tsv")
        self.assertEqual((a["structure_status"], a["assembly_status"]), ("ok", "partial"))
        self.assertEqual(a["hotspot_sc_fraction"], selected["hotspot_sc_fraction"])
        self.assertEqual((b["structure_status"], b["assembly_status"]), ("partial", "partial"))
        self.assertEqual(
            json.loads((out / "manifest.json").read_text())["structure"]["cache_hits"], 1
        )

    def test_assembly_status_extremes(self):
        pdb = self.root / "pair.pdb"
        out = self.root / "run"
        for ca_only, status in [(False, "ok"), (True, "insufficient_atoms")]:
            fixture(pdb, two=True, alpha_only=ca_only)
            self.execute("assess", "--structure", pdb, "--chain", "A", "-o", out)
            self.assertEqual(table(out / "properties.tsv")[0]["assembly_status"], status)

    def test_structural_pareto_requires_complete_partners(self):
        base = dict(
            host="ecoli",
            protein_class="soluble",
            target_copies=1,
            copies=1,
            group="same",
            growth_c=37,
            mode="Lysate",
            usability=0.5,
            Na4vSS=1,
            hotspot_sc_fraction=0.25,
            Tm_C=50,
            structure_status="ok",
        )
        rows = [dict(base, seq_sha256="a"), dict(base, seq_sha256="b", assembly_status="partial")]
        compare(rows, "hotspot_sc_fraction")
        self.assertEqual([r["pareto"] for r in rows], ["no_comparator", "review_structure"])
        compare(rows)
        self.assertEqual([r["pareto"] for r in rows], ["front", "front"])

    def benchmark(self, score, *more, status_columns=2):
        predictions = self.root / "scores.tsv"
        labels = self.root / "labels.tsv"
        out = self.root / "comparison.json"
        rows = [
            [
                "job",
                "chain",
                "Na4vSS",
                "hotspot_sc_fraction",
                "structure_status",
                "assembly_status",
            ],
            ["a", "A", "0", "0", "ok", "ok"],
            ["b", "A", "1", "1", "ok", "ok"],
            ["c", "A", "1", "0", "ok", "partial"],
            ["d", "A", "1", "0", "partial", "partial"],
            ["e", "A", "1", "", "insufficient_atoms", "insufficient_atoms"],
        ]
        predictions.write_text("".join("\t".join(r[: 4 + status_columns]) + "\n" for r in rows))
        labels.write_text("job\tchain\tlabel\na\tA\t0\nb\tA\t1\nc\tA\t1\nd\tA\t1\ne\tA\t1\n")
        self.execute(
            "benchmark",
            "--predictions",
            predictions,
            "--labels",
            labels,
            "--task",
            "binary",
            "--score",
            score,
            *more,
            "-o",
            out,
        )
        return json.loads(out.read_text())

    def test_structure_in_either_column_filters_both_scores(self):
        for score, baseline in [
            ("Na4vSS", "hotspot_sc_fraction"),
            ("hotspot_sc_fraction", "Na4vSS"),
        ]:
            report = self.benchmark(score, "--baseline", baseline)
            self.assertEqual(report["n_used"], 2)
            self.assertEqual(report["excluded"]["incomplete_structure"], 3)
            self.assertEqual(report["n_incomplete_structures_used"], 0)
            self.assertEqual(report["score_minus_baseline"]["auroc"], 0)

    def test_descriptive_opt_in_still_requires_scores(self):
        report = self.benchmark("hotspot_sc_fraction", "--include-partial-structures")
        self.assertTrue(report["include_partial_structures"])
        self.assertEqual(report["n_used"], 4)
        self.assertEqual(report["excluded"]["no_score"], 1)
        self.assertEqual(report["n_incomplete_structures_used"], 2)

    def test_sequence_only_and_older_tables(self):
        sequence = self.benchmark("Na4vSS")
        self.assertEqual(sequence["n_used"], 5)
        self.assertNotIn("incomplete_structure", sequence["excluded"])
        old = self.benchmark("hotspot_sc_fraction", status_columns=1)
        self.assertEqual(old["n_used"], 3)
        self.assertEqual(old["excluded"]["incomplete_structure"], 2)
        custom = self.benchmark("hotspot_sc_fraction", status_columns=0)
        self.assertEqual(custom["n_used"], 4)
        self.assertEqual(custom["excluded"]["no_score"], 1)
