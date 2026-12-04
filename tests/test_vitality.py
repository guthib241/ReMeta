"""Outcome flags with VITALITY Study I's definitions.

Xu C et al. Investigating the impact of trial retractions on the healthcare
evidence ecosystem (VITALITY Study I). BMJ 2025;389:e082068,
doi:10.1136/bmj-2024-082068. Methods, "Outcomes" and "Statistical
analysis", define:

  - a change in direction: "shifted from odds ratio >1 to odds ratio <1 or
    vice versa", whatever the significance;
  - a change in significance: p "shifted from <0.05 to >0.05 or vice versa";
  - a change in magnitude "by more than 50%";
  - "substantially affected": "changed both the direction of the effect size
    and the significance of the P value or ... changed the direction of the
    effect size while the P value remained significant";
  - a special case when all the studies in a meta-analysis were retracted:
    "the results shifted from providing evidence for the outcome to
    providing no evidence at all".

ReMeta's own severity ladder is stricter about direction (it flags a
reversal only when the original was significant). These flags sit beside it
so results can be compared with the published study.
"""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from remeta import MetaAnalysis, Severity, Study, analyse
from tests.helpers import run_cli


def meta(rows, **kwargs) -> MetaAnalysis:
    studies = [Study(id=sid, yi=y, vi=v, retracted=r) for sid, y, v, r in rows]
    params = dict(id="m", measure="MD", model="fixed", studies=studies)
    params.update(kwargs)
    return MetaAnalysis(**params)


# Fixed-effect scenarios with equal or simple weights, so each is checkable
# by hand. Each row: id, yi, vi, retracted.
DIRECTION_ONLY = [("r", 0.3, 0.04, True), ("a", -0.05, 0.04, False), ("b", -0.02, 0.04, False)]
DIRECTION_AND_SIGNIFICANCE = [("r", 1.0, 0.01, True), ("a", -0.1, 0.04, False), ("b", -0.1, 0.04, False)]
DIRECTION_STAYS_SIGNIFICANT = [("r", 2.0, 0.01, True), ("a", -0.5, 0.01, False), ("b", -0.5, 0.01, False)]
SIGNIFICANCE_ONLY = [("r", 0.5, 0.01, True), ("a", 0.1, 0.04, False), ("b", 0.1, 0.04, False)]


class TestDefinitions(unittest.TestCase):
    def test_direction_change_counts_any_crossing_of_the_null(self):
        """0.077 (p 0.51) to -0.035 (p 0.80): VITALITY counts it, ReMeta's ladder does not."""
        impact = analyse(meta(DIRECTION_ONLY))
        flags = impact.vitality
        assert flags is not None
        self.assertTrue(flags.direction_changed)
        self.assertFalse(flags.significance_changed)
        self.assertFalse(flags.substantially_affected)
        self.assertFalse(impact.direction_reversed)

    def test_direction_and_significance_both_changed(self):
        flags = analyse(meta(DIRECTION_AND_SIGNIFICANCE)).vitality
        assert flags is not None
        self.assertTrue(flags.direction_changed)
        self.assertTrue(flags.significance_changed)
        self.assertTrue(flags.both_changed)
        self.assertTrue(flags.substantially_affected)

    def test_direction_changed_while_still_significant(self):
        impact = analyse(meta(DIRECTION_STAYS_SIGNIFICANT))
        flags = impact.vitality
        assert flags is not None
        self.assertTrue(flags.direction_changed)
        self.assertFalse(flags.significance_changed)
        self.assertTrue(flags.substantially_affected)
        self.assertIs(impact.severity, Severity.REVERSED)

    def test_significance_change_alone_is_not_substantial(self):
        flags = analyse(meta(SIGNIFICANCE_ONLY)).vitality
        assert flags is not None
        self.assertFalse(flags.direction_changed)
        self.assertTrue(flags.significance_changed)
        self.assertFalse(flags.substantially_affected)

    def test_magnitude_change_of_more_than_half(self):
        """0.367 to 0.1 is a 72.7% change on the reporting scale."""
        impact = analyse(meta(SIGNIFICANCE_ONLY))
        assert impact.vitality is not None and impact.evolution_pct is not None
        self.assertAlmostEqual(impact.evolution_pct, -72.7272727, places=5)
        self.assertTrue(impact.vitality.magnitude_changed_over_50pct)

    def test_a_forty_percent_change_is_not_more_than_half(self):
        """0.167 to 0.1."""
        rows = [("r", 0.3, 0.04, True), ("a", 0.1, 0.04, False), ("b", 0.1, 0.04, False)]
        impact = analyse(meta(rows))
        assert impact.vitality is not None and impact.evolution_pct is not None
        self.assertAlmostEqual(impact.evolution_pct, -40.0, places=9)
        self.assertFalse(impact.vitality.magnitude_changed_over_50pct)


class TestEdgeCases(unittest.TestCase):
    def test_all_retracted_is_the_special_case(self):
        """No evidence remains: counted as changed in direction, significance and size.

        The paper names the special case for direction and significance; its
        published magnitude count (659) shows it was counted there too, since
        without the 205 all-retracted analyses the count is 438. See
        tests/test_vitality_validation.py.
        """
        rows = [("a", 0.2, 0.04, True), ("b", 0.3, 0.04, True)]
        impact = analyse(meta(rows))
        self.assertIs(impact.severity, Severity.UNPOOLABLE)
        flags = impact.vitality
        assert flags is not None
        self.assertTrue(flags.no_evidence_remains)
        self.assertTrue(flags.direction_changed)
        self.assertTrue(flags.significance_changed)
        self.assertTrue(flags.substantially_affected)
        self.assertTrue(flags.magnitude_changed_over_50pct)

    def test_a_single_survivor_gets_no_flags(self):
        """ReMeta does not pool one study, so it does not pretend to compare."""
        rows = [("a", 0.2, 0.04, True), ("b", 0.3, 0.04, False)]
        impact = analyse(meta(rows))
        self.assertIs(impact.severity, Severity.UNPOOLABLE)
        self.assertIsNone(impact.vitality)

    def test_an_unverified_analysis_gets_no_flags(self):
        impact = analyse(meta(DIRECTION_AND_SIGNIFICANCE, reported_estimate=5.0))
        self.assertIs(impact.severity, Severity.UNVERIFIED)
        self.assertIsNone(impact.vitality)

    def test_nothing_retracted_means_nothing_changed(self):
        rows = [(sid, y, v, False) for sid, y, v, _ in DIRECTION_ONLY]
        flags = analyse(meta(rows)).vitality
        assert flags is not None
        self.assertFalse(any((flags.direction_changed, flags.significance_changed,
                              flags.substantially_affected, flags.no_evidence_remains)))
        self.assertFalse(flags.magnitude_changed_over_50pct)


class TestReporting(unittest.TestCase):
    def _file(self, rows) -> Path:
        payload = {"id": "v", "measure": "MD", "model": "fixed",
                   "studies": [{"id": sid, "yi": y, "vi": v, "retracted": r}
                               for sid, y, v, r in rows]}
        tmp = Path(tempfile.mkdtemp()) / "v.json"
        tmp.write_text(json.dumps(payload), encoding="utf-8")
        return tmp

    def test_json_carries_every_flag(self):
        _, out, _ = run_cli("check", str(self._file(DIRECTION_AND_SIGNIFICANCE)), "--json")
        flags = json.loads(out)["results"][0]["vitality"]
        self.assertEqual(flags, {
            "direction_changed": True,
            "significance_changed": True,
            "both_changed": True,
            "magnitude_changed_over_50pct": True,
            "substantially_affected": True,
            "no_evidence_remains": False,
        })

    def test_json_flags_are_null_without_a_comparison(self):
        rows = [("a", 0.2, 0.04, True), ("b", 0.3, 0.04, False)]
        _, out, _ = run_cli("check", str(self._file(rows)), "--json")
        self.assertIsNone(json.loads(out)["results"][0]["vitality"])

    def test_text_report_names_the_criteria_met(self):
        _, out, _ = run_cli("check", str(self._file(DIRECTION_ONLY)), "--no-color")
        self.assertIn("VITALITY", out)
        self.assertIn("direction changed", out)


if __name__ == "__main__":
    unittest.main()
