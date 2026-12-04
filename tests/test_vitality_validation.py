"""ReMeta's change flags against VITALITY Study I's 3,902 real recalculations.

data/validation/vitality-study-1.csv holds, for every meta-analysis the study
replicated, the pooled result before and after the retracted trials were
removed (CC BY 4.0, see data/validation/README.md). Running ReMeta's own
flag code over it must reproduce the counts the paper publishes in its
Results: 392 changed direction, 692 changed significance, 218 both, 866
either, 659 changed in magnitude by more than 50%, and 218 substantially
affected, from 68 reviews.

The published data file was updated after the analysis behind some of those
counts, so exact agreement is not expected. Agreement is required within 20
analyses, about half a percentage point of 3,902, and ReMeta's own counts are
pinned so any change to the flags shows up here.
"""

from __future__ import annotations

import importlib.util
import unittest

from tests.helpers import REPO_ROOT

_SPEC = importlib.util.spec_from_file_location(
    "validate_vitality", REPO_ROOT / "scripts" / "validate_vitality.py")
validate_vitality = importlib.util.module_from_spec(_SPEC)
assert _SPEC.loader is not None
_SPEC.loader.exec_module(validate_vitality)

DATA = REPO_ROOT / "data" / "validation" / "vitality-study-1.csv"


class TestAgainstVitality(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = validate_vitality.tally(DATA)

    def test_every_replicated_analysis_is_read(self):
        self.assertEqual(self.result["analyses"], 3902)
        self.assertEqual(self.result["no_evidence_remains"], 205)

    def test_counts_agree_with_the_paper(self):
        for name, published in validate_vitality.PUBLISHED.items():
            with self.subTest(outcome=name):
                self.assertLessEqual(abs(self.result[name] - published), 20,
                                     f"{name}: ReMeta {self.result[name]}, paper {published}")

    def test_remetas_counts_are_pinned(self):
        self.assertEqual(
            {k: self.result[k] for k in validate_vitality.PUBLISHED},
            {
                "direction_changed": 397,
                "significance_changed": 693,
                "both_changed": 222,
                "either_changed": 868,
                "magnitude_changed_over_50pct": 643,
                "substantially_affected": 225,
                "reviews_substantially_affected": 74,
            },
        )

    def test_the_magnitude_change_is_on_the_reporting_scale(self):
        """The paper does not say; its own count settles it.

        On the log scale the count would be 1,001, against the paper's 659.
        """
        log_scale = validate_vitality.tally(DATA, log_scale_magnitude=True)
        self.assertGreater(abs(log_scale["magnitude_changed_over_50pct"] - 659), 300)
        self.assertLess(abs(self.result["magnitude_changed_over_50pct"] - 659), 20)

    def test_the_all_retracted_special_case_counts_as_a_magnitude_change(self):
        """Without it the count is 438, which the paper's 659 rules out."""
        self.assertEqual(self.result["magnitude_changed_over_50pct"]
                         - self.result["no_evidence_remains"], 438)


if __name__ == "__main__":
    unittest.main()
