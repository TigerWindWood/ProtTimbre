"""Test with real CPU calculations and explicitly synthetic model responses."""

import csv
import io
import json
import random
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

from prottimbre.benchmark import metrics
from prottimbre.cli import main
from prottimbre.common import ENDPOINTS, canonical, digest
from prottimbre.doctor import net_files
from prottimbre.reports import compare, front

EX = Path(__file__).resolve().parents[1] / "examples"


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


class Pipeline(unittest.TestCase):
    def setUp(self):
        root = tempfile.TemporaryDirectory()
        self.addCleanup(root.cleanup)
        self.root = Path(root.name)
        self.out = self.root / "output"
        self.fasta = self.root / "test.fa"
        self.fasta.write_text(
            ">a description\nACDEFGHIKLMNPQRSTVWY\n>b\nDEDEDEDEDE\n>dup\nacdefghiklmnpqrstvwy\n"
        )

    def call(self, *argv):
        stream = io.StringIO()
        with redirect_stdout(stream), redirect_stderr(stream):
            code = main(list(map(str, argv)))
        self.log = stream.getvalue()
        return code

    def go(self, *args, code=0):
        ret = self.call("assess", "--fasta", self.fasta, "-o", self.out, *args)
        self.assertEqual(ret, code, self.log)
        if ret != 1:
            return table(self.out / "properties.tsv")

    def manifest(self):
        return json.loads((self.out / "manifest.json").read_text())

    def test_real_descriptors_and_aggregation(self):
        a, b, c = self.go()
        self.assertAlmostEqual(float(a["MW_Da"]), 2395.7134)
        self.assertAlmostEqual(float(a["GRAVY"]), -0.49)
        self.assertAlmostEqual(float(a["Na4vSS"]), -2.953)
        self.assertAlmostEqual(float(b["Na4vSS"]), -162.4)
        self.assertEqual(b["nHS"], "0")
        self.assertEqual(a["seq_sha256"], c["seq_sha256"])
        self.assertEqual(self.manifest()["unique_sequences"], 2)
        self.assertEqual(a["solubility"], "")
        self.assertEqual(a["netsolp_status"], "disabled")
        self.assertEqual(len(table(self.out / "biophysics.tsv")), 3)
        self.assertEqual(
            self.manifest()["sha256"]["properties.tsv"],
            digest((self.out / "properties.tsv").read_text()),
        )

    def test_prediction_counts_use_chains_instead_of_cache_keys(self):
        self.go()
        self.assertIn("Prediction coverage 3/15 (partial)", self.log)
        self.assertIn("Rows with all endpoints 0/3", self.log)
        coverage = self.manifest()["coverage"]
        self.assertEqual(coverage["by_property"]["aggregation"]["statuses"], {"computed": 3})
        self.assertEqual(coverage["by_property"]["solubility"]["statuses"], {"disabled": 3})
        self.assertEqual(self.manifest()["stats"]["aggrescan"]["computed"], 2)
        self.go("--require-all", code=3)
        cached = self.manifest()["coverage"]["by_property"]["aggregation"]
        self.assertEqual(cached["statuses"], {"cached": 3})
        self.assertEqual(cached["predicted"], 3)

    def test_no_predictions_and_skipped_reasons(self):
        self.go("--only", "descriptors")
        self.assertIn("Prediction coverage 0/15 (none)", self.log)
        self.assertEqual(self.manifest()["coverage"]["predicted"], 0)
        self.go("--config", EX / "models.json", "--only", "netsolp")
        by_prop = self.manifest()["coverage"]["by_property"]
        for prop in ("solubility", "soluble_expression"):
            self.assertEqual(by_prop[prop]["statuses"], {"needs_ecoli_host": 3})

    def test_verify_legacy_coverage_without_models_or_cache(self):
        self.go()
        manifest = self.manifest()
        original = manifest.pop("coverage")
        (self.out / "manifest.json").write_text(canonical(manifest))
        (self.out / "cache.sqlite").unlink()
        before = {p.name: p.read_bytes() for p in self.out.iterdir()}
        with patch("prottimbre.cli.solve", side_effect=AssertionError):
            self.assertEqual(self.call("verify", self.out, "--json"), 0, self.log)
            self.assertEqual(json.loads(self.log)["coverage"], original)
            self.assertEqual(self.call("verify", self.out, "--require-all"), 3)
        self.assertEqual({p.name: p.read_bytes() for p in self.out.iterdir()}, before)

    def test_verify_rejects_corrupt_file_and_missing_predictions(self):
        self.go()
        evidence = self.out / "biophysics.tsv"
        header = evidence.read_text().splitlines()[0] + "\n"
        evidence.write_text(header)
        self.assertEqual(self.call("verify", self.out), 1)
        self.assertIn("SHA-256 mismatch", self.log)
        manifest = self.manifest()
        manifest["sha256"]["biophysics.tsv"] = digest(header)
        (self.out / "manifest.json").write_text(canonical(manifest))
        self.assertEqual(self.call("verify", self.out), 1)
        self.assertIn("Missing predicted evidence", self.log)

    def test_verify_rejects_wrong_manifest_counts_and_unlisted_tables(self):
        self.go()
        manifest = self.manifest()
        path = self.out / "manifest.json"
        for key, value in [
            ("rows", 99),
            ("unique_sequences", 99),
            ("measurement_rows", 99),
            ("predictions_per_property", {}),
            ("coverage", {}),
            ("sha256", {**manifest["sha256"], "../extra": "unexpected"}),
        ]:
            with self.subTest(field=key):
                path.write_text(canonical({**manifest, key: value}))
                self.assertEqual(self.call("verify", self.out), 1)
        path.write_text(canonical(manifest))
        (self.out / "residues.tsv").write_text("old output")
        self.assertEqual(self.call("verify", self.out), 1)
        self.assertIn("Unlisted residues.tsv", self.log)

    def test_verify_rejects_duplicate_or_misassigned_evidence(self):
        self.go()
        path = self.out / "biophysics.tsv"
        content = path.read_text()
        for changed in (
            content + content.splitlines(keepends=True)[1],
            content.replace("chain A,", "chain B,", 1),
        ):
            path.write_text(changed)
            manifest = self.manifest()
            manifest["sha256"]["biophysics.tsv"] = digest(changed)
            (self.out / "manifest.json").write_text(canonical(manifest))
            self.assertEqual(self.call("verify", self.out), 1)
            self.assertIn("inconsistent prediction", self.log)

    def test_cache_context_and_other_job(self):
        path = self.root / "shared.sqlite"
        self.go("--cache", path)
        self.out = self.root / "second"
        self.fasta.write_text(">new\nDEDEDEDEDE\n")
        b = self.go("--cache", path)[0]
        self.assertEqual(b["descriptors_status"], "cached")
        c = self.go("--cache", path, "--ph", "5")[0]
        self.assertEqual(c["aggrescan_status"], "cached")
        self.assertEqual(c["descriptors_status"], "computed")
        self.assertNotEqual(b["charge"], c["charge"])
        self.assertEqual(self.go("--cache", path, "--refresh")[0]["aggrescan_status"], "computed")

    def test_bad_input(self):
        for raw in [">a\nAAAAA\n>a\nVVVVV", ">a\n", ">a\nAC-D", ">=SIGN\nAAAAA", "AAAAA"]:
            self.fasta.write_text(raw)
            self.go(code=1)

    def test_short_ambiguous(self):
        self.fasta.write_text(">a\nXXXXX\n>b\nAG\n")
        a, b = self.go("--require-all", code=3)
        self.assertEqual(a["descriptors_status"], "noncanonical")
        self.assertEqual(b["aggrescan_status"], "length_lt_5")
        self.assertEqual(a["Na4vSS"], "")

    def test_plan_and_hash(self):
        data = {"jobs": {"j1": {"job": "j1", "proteins": {"A": "ACDEFG", "B": "ACDEFG"}}}}
        data["plan_id"] = digest(canonical(data))
        p = self.root / "plan.json"
        p.write_text(canonical(data))
        cmd = ["assess", "--run", self.root, "-o", self.out]
        self.assertEqual(self.call(*cmd), 0, self.log)
        self.assertEqual(len(table(self.out / "biophysics.tsv")), 2)
        self.assertEqual(self.call(*cmd, "--chain", "B"), 0, self.log)
        self.assertEqual(table(self.out / "properties.tsv")[0]["chain"], "B")
        self.assertEqual(self.call(*cmd, "--chain", "C"), 1)
        data["jobs"]["j1"]["proteins"]["B"] = "VVD"
        p.write_text(canonical(data))
        self.assertEqual(self.call(*cmd), 1)

    def test_mixed_and_missing_context(self):
        self.fasta.write_text(">a\n" + "D" * 1023 + "\n>b\nNNDPFT\n")
        m = self.root / "metadata.tsv"
        m.write_text("job\tchain\tprotein_class\nb\tA\tmembrane\n")
        a, b = self.go(
            "--config",
            EX / "models.json",
            "--metadata",
            m,
            "--host",
            "ecoli",
            "--only",
            "netsolp",
            "deepstabp",
        )
        self.assertEqual(a["netsolp_status"], "length_gt_1022")
        self.assertEqual(a["deepstabp_status"], "needs_growth_c_and_mode")
        self.assertEqual(b["netsolp_status"], "outside_expression_scope")
        self.assertEqual(
            self.go("--config", EX / "models.json", "--only", "netsolp")[1]["netsolp_status"],
            "needs_ecoli_host",
        )

    def test_measurement_zero_and_duplicate(self):
        fn = self.root / "measured.tsv"
        row = "a\tsolubility\tmeasured\t0\tmg/mL\tbuffer X\tfixture\tr1\n"
        head = "job\tproperty\tevidence\tvalue\tunit\tcontext\tsource\treplicate\n"
        fn.write_text(head + row)
        self.go("--measurements", fn)
        self.assertEqual(table(self.out / "biophysics.tsv")[-1]["value"], "0")
        coverage = self.manifest()["coverage"]["by_property"]["solubility"]
        self.assertEqual((coverage["measurements"], coverage["predicted"]), (1, 0))
        self.assertEqual(self.call("verify", self.out), 0, self.log)
        fn.write_text(head + row + row)
        self.go("--measurements", fn, code=1)

    def test_missing_external_tool(self):
        args = [
            "--config",
            EX / "models.json",
            "--host",
            "ecoli",
            "--only",
            "netsolp",
            "descriptors",
        ]
        with patch("prottimbre.adapters.external", side_effect=FileNotFoundError("fixture")):
            r = self.go(*args, code=2)[0]
        self.assertTrue(r["MW_Da"])
        self.assertEqual(r["usability"], "")
        self.assertEqual(r["netsolp_status"], "failed")
        self.assertEqual(self.manifest()["stats"]["netsolp"]["failed"], 2)
        by_prop = self.manifest()["coverage"]["by_property"]
        self.assertEqual(by_prop["soluble_expression"]["statuses"], {"failed": 3})
        self.assertEqual(self.call("verify", self.out, "--require-all"), 2, self.log)

    @staticmethod
    def synthetic_external(cmd, cwd, log):
        def option(flag):
            return cmd[cmd.index(flag) + 1]

        if "--FASTA_PATH" in cmd:
            assert option("--PREDICTION_TYPE") == "SU"
            lines = Path(option("--FASTA_PATH")).read_text().splitlines()
            pairs = list(zip(lines[::2], lines[1::2]))
            # Deliberately reverse rows to ensure joins never depend on input order.
            Path(option("--OUTPUT_PATH")).write_text(
                "sid,fasta,predicted_solubility,predicted_usability\n"
                + "".join(f"{key[1:]},{seq},0.7,{len(seq) / 100}\n" for key, seq in reversed(pairs))
            )
        elif "--input-path" in cmd:
            dest = Path(option("--output-dir"))
            dest.mkdir()
            for path in Path(option("--input-path")).glob("*.fa"):
                header, seq = path.read_text().splitlines()
                assert header[1:] == path.stem
                (dest / (path.stem + ".json")).write_text(
                    json.dumps(
                        [
                            {"rank": i, "probability": p, seq: i}
                            for i, p in enumerate((0.6, 0.3, 0.1), 1)
                        ]
                    )
                )
        else:
            info = json.loads(Path(cmd[-2]).read_text())
            rows = info["fasta"]
            assert all(" " in line["sequence"] for line in rows)
            Path(cmd[-1]).write_text(
                json.dumps([{"Protein": r["header"], "Tm": info["growth_temp"] + 10} for r in rows])
            )

    def test_three_external_contracts_and_context(self):
        args = [
            "--config",
            EX / "models.json",
            "--protein-class",
            "soluble",
            "--host",
            "ecoli",
            "--growth-c",
            "25",
            "--mode",
            "Cell",
            "--target-copies",
            "1",
            "--group",
            "same",
            "--pareto",
            "--require-all",
        ]
        with patch("prottimbre.adapters.external", side_effect=self.synthetic_external) as call:
            a, b, c = self.go(*args)
            self.assertEqual(call.call_count, 3)
            self.assertEqual(a["n_predicted"], "5")
            self.assertEqual(self.manifest()["coverage"]["complete_rows"], 3)
            self.assertIn("Prediction coverage 15/15 (complete)", self.log)
            self.assertEqual(self.call("verify", self.out, "--require-all"), 0, self.log)
            self.assertEqual(a["Tm_C"], "35.0")
            self.assertEqual(b["usability"], "0.1")
            self.assertEqual(a["usability"], "0.2")
            self.assertEqual(c["copies"], "1")
            self.assertEqual(c["target_match"], "1")
            evidence = table(self.out / "biophysics.tsv")
            self.assertEqual(len(evidence), 15)
            self.assertEqual({r["property"] for r in evidence}, set(ENDPOINTS))
            self.go(*args)
            self.assertEqual(call.call_count, 3)
            d = self.go(*args, "--growth-c", 30)[0]
            self.assertEqual(call.call_count, 4)
            self.assertEqual(d["Tm_C"], "40.0")

    def test_reject_incomplete_batch(self):
        args = ["--config", EX / "models.json", "--host", "ecoli", "--only", "netsolp"]
        with patch("prottimbre.engine.invoke", return_value=[]):
            self.go(*args, code=2)
        with patch("prottimbre.adapters.external", side_effect=self.synthetic_external):
            self.assertEqual(self.go(*args)[0]["netsolp_status"], "computed")

    def test_doctor(self):
        self.assertEqual(self.call("doctor"), 0)
        self.assertEqual(len(list(net_files({"models": "/x", "model": "ESM1b"}))), 11)
        self.assertEqual(len(list(net_files({"models": "/x", "model": "Distilled"}))), 3)

    def test_benchmark_counts(self):
        labels = self.root / "labels.tsv"
        labels.write_text("job\tchain\tlabel\na\tA\t1\nb\tA\t0\ndup\tA\t\nmiss\tA\t1\n")
        self.go()
        out = self.root / "report.json"
        self.assertEqual(
            self.call(
                "benchmark",
                "--predictions",
                self.out / "properties.tsv",
                "--labels",
                labels,
                "--task",
                "binary",
                "--score",
                "Na4vSS",
                "-o",
                out,
            ),
            0,
            self.log,
        )
        summary = json.loads(out.read_text())
        self.assertEqual(summary["n_used"], 2)
        self.assertEqual(summary["excluded"]["unmatched_id"], 1)
        self.assertEqual(summary["excluded"]["no_label"], 1)
        self.assertNotIn("mcc", summary["metrics"])


class Scoring(unittest.TestCase):
    def test_front_with_ties(self):
        rng = random.Random(80)
        for _ in range(30):
            points = [tuple(rng.randint(0, 5) for i in range(3)) for j in range(40)]
            expected = {
                p
                for p in points
                if not any(p != q and all(a <= b for a, b in zip(q, p)) for q in points)
            }
            self.assertEqual(front(points), expected)

    def test_comparable_cohorts_only(self):
        base = dict(
            host="ecoli",
            protein_class="soluble",
            target_copies=2,
            copies=2,
            group="a",
            growth_c=37,
            mode="Cell",
            usability=0.7,
            Na4vSS=0.5,
            Tm_C=50,
        )
        records = [
            {**base, "seq_sha256": str(i), **diff}
            for i, diff in enumerate(
                [
                    {},
                    {"usability": 0.6},
                    {"group": "b"},
                    {"copies": 1},
                    {"protein_class": "membrane"},
                    {"mode": "Lysate"},
                ]
            )
        ]
        compare(records)
        self.assertEqual(
            [r["pareto"] for r in records],
            [
                "front",
                "dominated",
                "no_comparator",
                "review_state",
                "out_of_scope",
                "no_comparator",
            ],
        )

    def test_binary_metrics(self):
        m = metrics([0, 1, 0, 1], [0.1, 0.8, 0.2, 0.7], "binary", 0.5)
        for col in ("accuracy", "mcc", "average_precision", "auroc"):
            self.assertEqual(m[col], 1)
        with self.assertRaises(ValueError):
            metrics([1, 1], [0.1, 0.2], "binary")

    def test_regression_and_association(self):
        m = metrics([1, 2, 3], [2, 3, 4], "regression")
        for k in ("mae", "rmse", "pearson", "spearman"):
            self.assertAlmostEqual(m[k], 1)
        self.assertIsNone(metrics([1, 1], [1, 2], "association")["spearman"])

    def test_multiclass(self):
        m = metrics(["1", "2", "4"], ["1", "2", "4"], "multiclass")
        self.assertEqual(m["macro_f1"], 1)
        self.assertEqual(m["mcc"], 1)
