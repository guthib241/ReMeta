"""The inputs researchers actually have.

A published forest plot prints each study as an estimate with its confidence
interval, "RR 0.74 [0.56, 0.96]", or gives group means, SDs and sample sizes.
Almost never yi and vi. These tests cover reading both directly.

Expected values are hand calculations shown inline, or the frozen
statsmodels and scipy references for standardised mean differences.
"""

from __future__ import annotations

import json
import math
import tempfile
import unittest
from pathlib import Path

from remeta import MetaAnalysis, Study, analyse, load, pool
from remeta.model import DataError
from remeta.stats import effect_size
from tests.helpers import reference, run_cli

REF = reference()
Z = REF["z_975"]


class TestEstimateWithInterval(unittest.TestCase):
    def test_ratio_and_interval_become_a_log_effect(self):
        s = Study(id="s", estimate=0.74, ci_low=0.56, ci_high=0.96)
        yi, vi = effect_size(s, "RR")
        self.assertAlmostEqual(yi, math.log(0.74), places=12)
        se = (math.log(0.96) - math.log(0.56)) / (2 * Z)
        self.assertAlmostEqual(vi, se ** 2, places=12)

    def test_difference_and_interval_stay_on_the_natural_scale(self):
        s = Study(id="s", estimate=2.0, ci_low=0.5, ci_high=3.5)
        yi, vi = effect_size(s, "MD")
        self.assertAlmostEqual(yi, 2.0, places=12)
        self.assertAlmostEqual(vi, (3.0 / (2 * Z)) ** 2, places=12)

    def test_negative_differences_are_fine(self):
        s = Study(id="s", estimate=-0.40, ci_low=-1.68, ci_high=0.89)
        yi, _ = effect_size(s, "MD")
        self.assertAlmostEqual(yi, -0.40, places=12)

    def test_a_ninety_percent_interval_uses_its_own_critical_value(self):
        s = Study(id="s", estimate=2.0, ci_low=0.5, ci_high=3.5, ci_level=0.90)
        _, vi = effect_size(s, "MD")
        z90 = 1.6448536269514722
        self.assertAlmostEqual(vi, (3.0 / (2 * z90)) ** 2, places=10)

    def test_ratio_bounds_must_be_positive(self):
        s = Study(id="s", estimate=0.74, ci_low=-0.1, ci_high=0.96)
        with self.assertRaises(DataError) as ctx:
            effect_size(s, "RR")
        self.assertIn("positive", str(ctx.exception))

    def test_estimate_outside_its_own_interval_is_refused(self):
        with self.assertRaises(DataError) as ctx:
            Study(id="s", estimate=1.20, ci_low=0.56, ci_high=0.96)
        self.assertIn("outside", str(ctx.exception))

    def test_inverted_interval_is_refused(self):
        with self.assertRaises(DataError):
            Study(id="s", estimate=0.74, ci_low=0.96, ci_high=0.56)

    def test_incomplete_interval_names_what_is_missing(self):
        with self.assertRaises(DataError) as ctx:
            Study(id="s", estimate=0.74, ci_low=0.56)
        self.assertIn("ci_high", str(ctx.exception))

    def test_ci_level_must_be_a_probability(self):
        with self.assertRaises(DataError):
            Study(id="s", estimate=2.0, ci_low=0.5, ci_high=3.5, ci_level=95)

    def test_round_trip_through_a_printed_forest_plot_passes_the_gate(self):
        """Effects printed to two decimals still reproduce the pooled result.

        This is the realistic path: a reader copies RR [CI] off a forest plot
        and ReMeta must land within VITALITY's tolerance of the original.
        """
        from remeta import GateState, check_gate
        exact = [Study(id="a", yi=-0.2, vi=0.03), Study(id="b", yi=-0.18, vi=0.035),
                 Study(id="c", yi=-0.12, vi=0.04), Study(id="d", yi=-0.6, vi=0.01)]
        truth = pool(exact, "RR", "random")
        printed = []
        for s in exact:
            se = math.sqrt(s.vi)
            printed.append(Study(
                id=s.id,
                estimate=round(math.exp(s.yi), 2),
                ci_low=round(math.exp(s.yi - Z * se), 2),
                ci_high=round(math.exp(s.yi + Z * se), 2),
            ))
        ma = MetaAnalysis(id="m", measure="RR", studies=printed,
                          reported_estimate=round(truth.estimate, 2),
                          reported_ci_low=round(truth.ci_low, 2),
                          reported_ci_high=round(truth.ci_high, 2))
        self.assertIs(check_gate(ma).state, GateState.REPRODUCED)


class TestAsymmetryWarning(unittest.TestCase):
    """A row whose estimate is off-centre in its own interval was usually mistyped.

    On the analysis scale a Wald interval is symmetric about its estimate.
    Rounding moves it a little; a large offset usually means a transcription
    error. ReMeta warns rather than refuses, because the gate will decide
    whether it matters.
    """

    def test_centred_row_carries_no_warning(self):
        studies = [Study(id="a", estimate=0.74, ci_low=0.56, ci_high=0.96),
                   Study(id="b", estimate=0.80, ci_low=0.60, ci_high=1.07)]
        self.assertEqual(pool(studies, "RR", "random").warnings, {})

    def test_off_centre_row_is_flagged(self):
        studies = [Study(id="typo", estimate=0.60, ci_low=0.56, ci_high=0.96),
                   Study(id="b", estimate=0.80, ci_low=0.60, ci_high=1.07)]
        warnings = pool(studies, "RR", "random").warnings
        self.assertIn("typo", warnings)
        self.assertIn("off-centre", warnings["typo"])
        self.assertNotIn("b", warnings)

    def test_never_fires_on_a_correctly_rounded_interval(self):
        """Seeded property check: Wald intervals rounded to 1-3 decimals, both scales.

        A warning on correctly copied data would teach users to ignore it.
        """
        import random
        rng = random.Random(20261113)
        checked = 0
        for measure, ratio in (("RR", True), ("MD", False)):
            for places in (1, 2, 3):
                for _ in range(500):
                    y = rng.uniform(-3, 3) if ratio else rng.uniform(-50, 50)
                    se = rng.uniform(0.01, 1.5) if ratio else rng.uniform(0.05, 20)
                    raw = (y, y - Z * se, y + Z * se)
                    if ratio:
                        raw = tuple(math.exp(x) for x in raw)
                    est, low, high = (round(x, places) for x in raw)
                    if low >= high or not low <= est <= high or (ratio and low <= 0):
                        continue
                    checked += 1
                    study = Study(id="s", estimate=est, ci_low=low, ci_high=high)
                    self.assertEqual(pool([study, Study(id="t", yi=0.0, vi=1.0)],
                                          measure, "fixed").warnings, {},
                                     msg=f"{measure} {est} [{low}, {high}]")
        self.assertGreater(checked, 2500)

    def test_warning_reaches_the_impact_notes_and_json(self):
        payload = {
            "id": "asym", "measure": "RR",
            "studies": [
                {"id": "typo", "estimate": 0.60, "ci_low": 0.56, "ci_high": 0.96},
                {"id": "b", "estimate": 0.80, "ci_low": 0.60, "ci_high": 1.07,
                 "retracted": True},
                {"id": "c", "estimate": 0.85, "ci_low": 0.62, "ci_high": 1.16},
            ],
        }
        tmp = Path(tempfile.mkdtemp()) / "asym.json"
        tmp.write_text(json.dumps(payload), encoding="utf-8")
        impact = analyse(load(tmp)[0])
        self.assertTrue(any("typo" in note and "off-centre" in note for note in impact.notes))
        _, out, _ = run_cli("check", str(tmp), "--json")
        result = json.loads(out)["results"][0]
        self.assertIn("typo", result["original"]["warnings"])


class TestMeansAndStandardDeviations(unittest.TestCase):
    def _row(self, i: int) -> dict:
        return REF["smd"][i]

    def _study(self, row: dict) -> Study:
        return Study(id="s", **{k: row[k] for k in (
            "mean_treat", "sd_treat", "n_treat", "mean_control", "sd_control", "n_control")})

    def test_mean_difference(self):
        s = Study(id="s", mean_treat=10.0, sd_treat=2.0, n_treat=20,
                  mean_control=8.0, sd_control=2.5, n_control=22)
        yi, vi = effect_size(s, "MD")
        self.assertAlmostEqual(yi, 2.0, places=12)
        self.assertAlmostEqual(vi, 2.0 ** 2 / 20 + 2.5 ** 2 / 22, places=12)

    def test_smd_revman5_matches_statsmodels(self):
        for i, row in enumerate(REF["smd"]):
            with self.subTest(row=i):
                yi, vi = effect_size(self._study(row), "SMD", smd_method="revman5")
                self.assertAlmostEqual(yi, row["revman5"]["yi"], places=10)
                self.assertAlmostEqual(vi, row["revman5"]["vi"], places=10)

    def test_smd_metafor_matches_the_exact_gamma_correction(self):
        for i, row in enumerate(REF["smd"]):
            with self.subTest(row=i):
                yi, vi = effect_size(self._study(row), "SMD", smd_method="metafor")
                self.assertAlmostEqual(yi, row["metafor"]["yi"], places=10)
                self.assertAlmostEqual(vi, row["metafor"]["vi"], places=10)

    def test_smd_cohen_is_the_uncorrected_difference(self):
        """Cohen's d with Borenstein's variance: N/(n1 n2) + d^2/(2N)."""
        row = self._row(0)
        yi, vi = effect_size(self._study(row), "SMD", smd_method="cohen")
        d = row["cohen_d"]
        n1, n2 = row["n_treat"], row["n_control"]
        self.assertAlmostEqual(yi, d, places=12)
        self.assertAlmostEqual(vi, (n1 + n2) / (n1 * n2) + d ** 2 / (2 * (n1 + n2)), places=12)

    def test_the_default_smd_convention_is_revman5(self):
        row = self._row(1)
        self.assertEqual(effect_size(self._study(row), "SMD"),
                         effect_size(self._study(row), "SMD", smd_method="revman5"))

    def test_exact_correction_is_close_to_the_approximation(self):
        """J(df) = 1 - 3/(4 df - 1) to within 1e-3 once df is moderate."""
        row = self._row(2)
        exact, _ = effect_size(self._study(row), "SMD", smd_method="metafor")
        approx, _ = effect_size(self._study(row), "SMD", smd_method="revman5")
        self.assertAlmostEqual(exact, approx, delta=1e-3)

    def test_means_cannot_produce_a_ratio(self):
        s = self._study(self._row(0))
        with self.assertRaises(DataError) as ctx:
            effect_size(s, "RR")
        self.assertIn("MD", str(ctx.exception))

    def test_standard_deviation_must_be_positive(self):
        with self.assertRaises(DataError):
            Study(id="s", mean_treat=1, sd_treat=0, n_treat=10,
                  mean_control=1, sd_control=1, n_control=10)

    def test_group_size_must_be_a_whole_number_of_at_least_two(self):
        for bad in (1, 0, 10.5):
            with self.subTest(n=bad):
                with self.assertRaises(DataError):
                    Study(id="s", mean_treat=1, sd_treat=1, n_treat=bad,
                          mean_control=1, sd_control=1, n_control=10)

    def test_incomplete_means_name_what_is_missing(self):
        with self.assertRaises(DataError) as ctx:
            Study(id="s", mean_treat=1, sd_treat=1, n_treat=10)
        self.assertIn("mean_control", str(ctx.exception))

    def test_unknown_smd_method_is_refused(self):
        studies = [self._study(self._row(0)), Study(id="t", **{k: self._row(1)[k] for k in (
            "mean_treat", "sd_treat", "n_treat", "mean_control", "sd_control", "n_control")})]
        with self.assertRaises(DataError):
            MetaAnalysis(id="m", measure="SMD", studies=studies, smd_method="glass")


class TestPrecedenceAndMixing(unittest.TestCase):
    def test_precomputed_effect_beats_an_interval(self):
        s = Study(id="s", yi=-0.5, vi=0.04, estimate=0.74, ci_low=0.56, ci_high=0.96)
        self.assertEqual(effect_size(s, "RR"), (-0.5, 0.04))

    def test_interval_beats_counts(self):
        s = Study(id="s", estimate=0.74, ci_low=0.56, ci_high=0.96,
                  events_treat=10, total_treat=100, events_control=20, total_control=100)
        yi, _ = effect_size(s, "RR")
        self.assertAlmostEqual(yi, math.log(0.74), places=12)

    def test_an_analysis_can_mix_input_types(self):
        studies = [
            Study(id="counts", events_treat=10, total_treat=100,
                  events_control=20, total_control=100),
            Study(id="interval", estimate=0.74, ci_low=0.56, ci_high=0.96),
            Study(id="effect", yi=-0.3, vi=0.02),
        ]
        result = pool(studies, "RR", "random")
        self.assertEqual(result.k, 3)

    def test_everything_loads_from_json(self):
        payload = {
            "id": "mixed", "measure": "SMD", "smd_method": "metafor",
            "studies": [
                {"id": "a", "mean_treat": 10.0, "sd_treat": 2.0, "n_treat": 20,
                 "mean_control": 8.0, "sd_control": 2.5, "n_control": 22},
                {"id": "b", "estimate": 0.5, "ci_low": 0.1, "ci_high": 0.9},
            ],
        }
        tmp = Path(tempfile.mkdtemp()) / "mixed.json"
        tmp.write_text(json.dumps(payload), encoding="utf-8")
        ma = load(tmp)[0]
        self.assertEqual(ma.smd_method, "metafor")
        self.assertEqual(pool(ma.studies, "SMD", "random", smd_method="metafor").k, 2)

    def test_pool_meta_uses_the_declared_smd_method(self):
        from remeta import pool_meta
        rows = REF["smd"][:3]
        studies = [self._means_study(f"s{i}", row) for i, row in enumerate(rows)]
        for method in ("revman5", "metafor", "cohen"):
            with self.subTest(method=method):
                ma = MetaAnalysis(id="m", measure="SMD", studies=studies, smd_method=method)
                self.assertEqual(pool_meta(ma).estimate,
                                 pool(studies, "SMD", "random", smd_method=method).estimate)
                self.assertEqual(pool_meta(ma).smd_method, method)

    def test_reports_name_the_smd_convention(self):
        payload = {
            "id": "smd", "measure": "SMD", "smd_method": "metafor",
            "studies": [{"id": f"s{i}", **{k: row[k] for k in MEANS}}
                        for i, row in enumerate(REF["smd"][:3])],
        }
        tmp = Path(tempfile.mkdtemp()) / "smd.json"
        tmp.write_text(json.dumps(payload), encoding="utf-8")
        _, out, _ = run_cli("check", str(tmp), "--no-color")
        self.assertIn("Hedges' g, exact correction", out)
        _, out, _ = run_cli("check", str(tmp), "--json")
        self.assertEqual(json.loads(out)["results"][0]["smd_method"], "metafor")

    @staticmethod
    def _means_study(sid: str, row: dict) -> Study:
        return Study(id=sid, **{k: row[k] for k in MEANS})


MEANS = ("mean_treat", "sd_treat", "n_treat", "mean_control", "sd_control", "n_control")


if __name__ == "__main__":
    unittest.main()
