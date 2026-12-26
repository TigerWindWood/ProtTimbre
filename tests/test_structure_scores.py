"""Check the frozen logistic comparisons using artificial scalar inputs only."""

import unittest

from prottimbre.structure_scores import CUTOFFS, score_pairs

ROW = dict(solubility=0.8, oracle_sol=0.95, plm_sol=0.15, protein_sol=0.335, wh_margin=-1.5)
FEATURES = dict(hp=0.25, ch=0.52, patch=0.08, compact=3.25, contacts=4.0)


class FrozenComparisons(unittest.TestCase):
    def test_reference_values_with_distinct_plm_and_oracle_scores(self):
        # Independent matrix calculation on a synthetic example in the frozen column order.
        expected = {
            "net_lr": 0.7213667811531086,
            "net_3d": 0.7611757040492675,
            "stack": 0.6754754998795055,
            "stack_3d": 0.6543243025419936,
        }
        scores = score_pairs(ROW, FEATURES)
        self.assertEqual(scores.keys(), expected.keys())
        for name, value in expected.items():
            self.assertAlmostEqual(scores[name], value, places=14)
        self.assertEqual(
            CUTOFFS,
            {
                "net_lr": 0.6030105865628722,
                "net_3d": 0.6073415844223224,
                "stack": 0.5755959505093443,
                "stack_3d": 0.5952467974681444,
            },
        )

    def test_partial_input_never_imputes_missing_values(self):
        self.assertEqual(score_pairs({}, FEATURES), {})
        self.assertEqual(set(score_pairs({"solubility": 0}, {})), {"net_lr"})
        self.assertEqual(set(score_pairs(ROW, {})), {"net_lr", "stack"})
        for key in FEATURES:
            partial = {k: v for k, v in FEATURES.items() if k != key}
            self.assertEqual(score_pairs(ROW, partial), score_pairs(ROW, {}))
        for key in ROW:
            wanted = set() if key == "solubility" else {"net_lr", "net_3d"}
            for blank in (None, ""):
                self.assertEqual(set(score_pairs({**ROW, key: blank}, FEATURES)), wanted)

    def test_zero_and_unrelated_columns(self):
        scores = score_pairs({k: 0 for k in ROW}, {k: 0 for k in FEATURES})
        self.assertEqual(scores.keys(), CUTOFFS.keys())
        self.assertTrue(all(0 < value < 1 for value in scores.values()))
        a = score_pairs(dict(ROW, hp=0.9, usability=0), dict(FEATURES, solubility=0, plddt=5))
        self.assertEqual(a, score_pairs(ROW, FEATURES))

    def test_reject_nonfinite_or_out_of_range_inputs(self):
        for invalid in (float("inf"), float("nan"), True, -0.1, 1.1):
            with self.assertRaises(ValueError):
                score_pairs(dict(ROW, solubility=invalid), FEATURES)
