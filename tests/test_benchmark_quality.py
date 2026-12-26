"""Preserve the distinction between experimental labels, scores and matching keys."""

import io
import json
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

from prottimbre.cli import main


class BenchmarkQuality(unittest.TestCase):
    def setUp(self):
        root = tempfile.TemporaryDirectory()
        self.addCleanup(root.cleanup)
        self.table = Path(root.name) / "data.tsv"
        self.out = Path(root.name) / "report.json"
        self.table.write_text(
            "job\tchain\tlabel\tlow\thigh\n"
            "a\tA\t1\t-3\t5\n"
            "b\tA\t1\t-2\t4\n"
            "c\tA\t0\t-1\t3\n"
            "d\tA\t0\t0\t2\n"
        )

    def evaluate(self, score, *extra, labels=None, task="binary", error=None):
        args = [
            "benchmark",
            "--predictions",
            self.table,
            "--labels",
            labels or self.table,
            "--score",
            score,
            "--task",
            task,
            "-o",
            self.out,
            *extra,
        ]
        output = io.StringIO()
        with redirect_stdout(output), redirect_stderr(output):
            code = main(list(map(str, args)))
        self.assertEqual(code, 1 if error else 0, output.getvalue())
        if error:
            self.assertIn(error, output.getvalue())
            self.assertFalse(self.out.exists())
            return None
        return json.loads(self.out.read_text())

    def test_independent_directions_include_cutoff_ties(self):
        primary = self.evaluate(
            "low",
            "--lower-is-positive",
            "--threshold",
            "-2",
            "--baseline",
            "high",
            "--baseline-threshold",
            "4",
        )
        self.assertTrue(primary["lower_is_positive"])
        self.assertFalse(primary["baseline_lower_is_positive"])
        self.assertEqual(primary["threshold"], -2)
        for metric in ("auroc", "average_precision", "accuracy", "mcc"):
            self.assertEqual(primary["metrics"][metric], 1)
            self.assertEqual(primary["score_minus_baseline"][metric], 0)
        swapped = self.evaluate(
            "high",
            "--threshold",
            "4",
            "--baseline",
            "low",
            "--baseline-lower-is-positive",
            "--baseline-threshold",
            "-2",
        )
        self.assertTrue(swapped["baseline_lower_is_positive"])
        self.assertEqual(swapped["baseline_metrics"], primary["metrics"])

    def test_ranking_direction_is_explicit_even_without_a_threshold(self):
        default = self.evaluate("low")
        self.assertFalse(default["lower_is_positive"])
        self.assertEqual(default["metrics"]["auroc"], 0)
        reverse = self.evaluate("low", "--lower-is-positive")
        self.assertEqual(reverse["metrics"]["auroc"], 1)
        self.assertNotIn("accuracy", reverse["metrics"])

    def test_threshold_reports_errors_for_both_classes(self):
        scores = self.evaluate("high", "--threshold", "3")["metrics"]
        self.assertEqual(scores["specificity"], 0.5)
        self.assertEqual(scores["sensitivity"], 1.0)
        self.assertEqual(scores["balanced_accuracy"], 0.75)

    def test_reject_self_scoring_and_matching_keys(self):
        alias = self.table.with_name("alias.tsv")
        alias.hardlink_to(self.table)
        self.evaluate("label", error="same column")
        self.evaluate("high", "--baseline", "label", labels=alias, error="same column")
        self.evaluate("job", "--label", "chain", task="multiclass", error="identifiers")

    def test_same_column_name_in_separate_tables_is_valid(self):
        labels = self.table.with_name("measured.tsv")
        labels.write_text("job\tchain\thigh\nb\tA\t1\nc\tA\t0\n")
        report = self.evaluate("high", "--label", "high", labels=labels)
        self.assertEqual(report["n_used"], 2)
        self.assertEqual(report["metrics"]["auroc"], 1)

    def test_invalid_direction_options(self):
        self.evaluate("high", "--lower-is-positive", task="regression", error="binary task")
        self.evaluate("high", "--baseline-lower-is-positive", error="requires --baseline")
