"""Validate external result formats without loading model weights."""

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from prottimbre.adapters import deepstabp, netsolp, stoic

BATCH = {"a": "ACDEFG"}
HEADER = "sid,fasta,predicted_solubility,predicted_usability"


class ExternalResults(unittest.TestCase):
    def read(self, adapter, payload):
        config = {
            "python": "python",
            "executable": "stoic",
            "server": "/server",
            "models": "/models",
            "model": "test",
            "api_dir": "/api",
            "growth_c": 25,
            "mode": "Cell",
        }
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = {
                stoic: root / "out" / "a.json",
                deepstabp: root / "out.json",
                netsolp: root / "predictions.csv",
            }[adapter]
            path.parent.mkdir(exist_ok=True)
            path.write_text(payload if isinstance(payload, str) else json.dumps(payload))
            with patch("prottimbre.adapters.external"):
                return dict(adapter(BATCH, config, root, root / "test.log"))["a"]

    def test_stoic_uses_single_chain_ranks_not_row_order(self):
        rows = [
            {"rank": 3.0, "probability": 0.001, "ACDEFG": 4},
            {"rank": 1.0, "probability": 0.912345678, "ACDEFG": 2},
            {"rank": 2.0, "probability": 0.05, "ACDEFG": 1},
        ]
        result = self.read(stoic, rows)
        self.assertEqual(result["copies"], 2)
        self.assertEqual(result["top1_score"], rows[1]["probability"])
        self.assertEqual(result["top3"], "2x=0.9123457,1x=0.05,4x=0.001")

    def test_stoic_tied_probabilities_and_roundoff(self):
        rows = [
            {"rank": 2, "probability": 0.50000001, "ACDEFG": 1},
            {"rank": 1, "probability": 0.50000001, "ACDEFG": 2},
        ]
        self.assertEqual(self.read(stoic, rows)["copies"], 2)

    def test_stoic_rejects_inconsistent_candidates(self):
        first = {"rank": 1, "probability": 0.6, "ACDEFG": 1}
        second = {"rank": 2, "probability": 0.3, "ACDEFG": 2}
        for edit, message in [
            ({"rank": 3}, "consecutive"),
            ({"rank": 1}, "consecutive"),
            ({"rank": 1.5}, "consecutive"),
            ({"rank": True}, "boolean"),
            ({"probability": 0.7}, "conflict"),
            ({"probability": 0.5}, "sum"),
            ({"probability": False}, "boolean"),
            ({"ACDEFG": 1}, "Duplicate oligomeric"),
            ({"ACDEFG": 1.5}, "copy number"),
            ({"ACDEFG": True}, "boolean"),
        ]:
            with self.subTest(edit=edit), self.assertRaisesRegex(ValueError, message):
                self.read(stoic, [first, {**second, **edit}])

    def test_netsolp_extra_model_columns_and_zero(self):
        data = HEADER + ",predicted_solubility_model_0\na,ACDEFG,0,1,0.2\n"
        self.assertEqual(self.read(netsolp, data), {"solubility": 0.0, "usability": 1.0})

    def test_netsolp_rejects_malformed_rows(self):
        for data, message in [
            (HEADER + ",predicted_usability\na,ACDEFG,0,1,0.3", "duplicate"),
            (HEADER + "\na,ACDEFG,0,1,0.2", "Ragged"),
            (HEADER + "\na,ACDEFG,0", "Ragged"),
            (HEADER + '\na,ACDEFG,0,"1', "Malformed"),
            (HEADER + "\na,ACDEF,0,1", "truncated"),
            (HEADER + "\nb,ACDEFG,0,1", "Unknown"),
        ]:
            with self.subTest(data=data), self.assertRaisesRegex(ValueError, message):
                self.read(netsolp, data)

    def test_deepstabp_accepts_extra_columns_and_zero(self):
        rows = [{"Protein": "a", "Tm": 0.0, "extra": None}]
        self.assertEqual(self.read(deepstabp, rows), {"Tm_C": 0.0})

    def test_deepstabp_rejects_malformed_json_results(self):
        for data, message in [
            ({"Protein": "a", "Tm": 50}, "list"),
            ([{"Protein": "a"}], "row"),
            ([{"Protein": "b", "Tm": 50}], "Unknown"),
            ([{"Protein": "a", "Tm": True}], "boolean"),
            ([{"Protein": "a", "Tm": None}], "numerical"),
            ([{"Protein": "a", "Tm": 10**400}], "numerical"),
            ('[{"Protein":"a","Tm":5,"Tm":50}]', "Duplicate field"),
        ]:
            with self.subTest(data=data), self.assertRaisesRegex(ValueError, message):
                self.read(deepstabp, data)
