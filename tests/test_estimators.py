"""tau-squared estimators, interval methods and prediction intervals.

Every expected value comes from tests/fixtures/reference_values.json, which
scripts/make_reference_fixtures.py computes with statsmodels (DerSimonian-
Laird, Paule-Mandel, Hartung-Knapp) and with direct numerical maximisation of
the likelihood in scipy (REML, ML). None of them is ReMeta checking itself.
"""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from remeta import GateState, MetaAnalysis, Study, analyse, check_gate, load, pool, pool_meta
from remeta.impact import leave_one_out
from remeta.model import DataError
from tests.helpers import DATA_DIR, reference, run_cli

REF = reference()
METHODS = ("DL", "REML", "ML", "PM")


def studies_for(name: str) -> list[Study]:
    entry = REF["pooling"][name]
    return [Study(id=f"s{i}", yi=y, vi=v) for i, (y, v) in enumerate(zip(entry["y"], entry["v"]))]


class TestTau2EstimatorsAgainstReferences(unittest.TestCase):
    """Each estimator on six datasets, from heterogeneous to tau-squared = 0."""

    def test_tau_squared(self):
        for name, entry in REF["pooling"].items():
            for method in METHODS:
                with self.subTest(dataset=name, method=method):
                    result = pool(studies_for(name), "MD", "random", tau2_method=method)
                    self.assertAlmostEqual(
                        result.tau_squared, entry["methods"][method]["tau2"], places=7
                    )

    def test_pooled_estimate_and_standard_error(self):
        for name, entry in REF["pooling"].items():
            for method in METHODS:
                with self.subTest(dataset=name, method=method):
                    ref = entry["methods"][method]
                    result = pool(studies_for(name), "MD", "random", tau2_method=method)
                    self.assertAlmostEqual(result.estimate, ref["estimate"], places=7)
                    self.assertAlmostEqual(result.se, ref["se"], places=7)

    def test_wald_interval(self):
        for name, entry in REF["pooling"].items():
            for method in METHODS:
                with self.subTest(dataset=name, method=method):
                    ref = entry["methods"][method]["wald_ci"]
                    result = pool(studies_for(name), "MD", "random", tau2_method=method)
                    self.assertAlmostEqual(result.ci_low, ref[0], places=7)
                    self.assertAlmostEqual(result.ci_high, ref[1], places=7)

    def test_bcg_reml_matches_the_published_metafor_output(self):
        """metafor's canonical dat.bcg REML example: tau^2 0.3132, -0.7145."""
        result = pool(studies_for("bcg_log_rr"), "MD", "random", tau2_method="REML")
        self.assertAlmostEqual(result.tau_squared, 0.3132, places=4)
        self.assertAlmostEqual(result.estimate, -0.7145, places=4)
        self.assertAlmostEqual(result.se, 0.1798, places=4)

    def test_the_default_is_unchanged(self):
        """DerSimonian-Laird with a Wald interval, exactly as before."""
        default = pool(studies_for("bcg_log_rr"), "MD", "random")
        self.assertEqual(default.tau2_method, "DL")
        self.assertEqual(default.ci_method, "wald")
        self.assertAlmostEqual(
            default.tau_squared, REF["pooling"]["bcg_log_rr"]["methods"]["DL"]["tau2"], places=9
        )

    def test_every_method_agrees_when_there_is_no_heterogeneity(self):
        fixed = pool(studies_for("homogeneous"), "MD", "fixed")
        for method in METHODS:
            with self.subTest(method=method):
                result = pool(studies_for("homogeneous"), "MD", "random", tau2_method=method)
                self.assertEqual(result.tau_squared, 0.0)
                self.assertAlmostEqual(result.estimate, fixed.estimate, places=12)

    def test_unknown_method_is_refused(self):
        with self.assertRaises(DataError) as ctx:
            pool(studies_for("bcg_log_rr"), "MD", "random", tau2_method="SJ")
        self.assertIn("REML", str(ctx.exception))


class TestHartungKnapp(unittest.TestCase):
    """Hartung-Knapp-Sidik-Jonkman intervals, t with k - 1 df."""

    def test_against_reference(self):
        for name, entry in REF["pooling"].items():
            for method in METHODS:
                ref = entry["methods"][method].get("hksj")
                if ref is None:
                    continue
                with self.subTest(dataset=name, method=method):
                    result = pool(studies_for(name), "MD", "random",
                                  tau2_method=method, ci_method="hksj")
                    self.assertAlmostEqual(result.se, ref["se"], places=7)
                    self.assertAlmostEqual(result.ci_low, ref["ci"][0], places=7)
                    self.assertAlmostEqual(result.ci_high, ref["ci"][1], places=7)
                    self.assertAlmostEqual(result.p_value, ref["p_value"], places=9)
                    self.assertEqual(result.df, ref["df"])

    def test_matches_statsmodels_directly(self):
        """The fixture also carries statsmodels' own HKSJ output for DL and PM."""
        for name, entry in REF["pooling"].items():
            for method in ("DL", "PM"):
                ref = entry["methods"][method]["hksj"]
                with self.subTest(dataset=name, method=method):
                    result = pool(studies_for(name), "MD", "random",
                                  tau2_method=method, ci_method="hksj")
                    self.assertAlmostEqual(result.se, ref["statsmodels_se"], places=7)
                    self.assertAlmostEqual(result.ci_low, ref["statsmodels_ci"][0], places=7)
                    self.assertAlmostEqual(result.ci_high, ref["statsmodels_ci"][1], places=7)

    def test_paule_mandel_scale_factor_is_exactly_one(self):
        """An identity: Paule-Mandel solves Q* = k - 1, so the HKSJ scale is 1.

        Holds whenever Paule-Mandel's tau-squared is positive.
        """
        for name in ("bcg_log_rr", "three_heterogeneous", "continuous_md", "seeded_k15"):
            with self.subTest(dataset=name):
                wald = pool(studies_for(name), "MD", "random", tau2_method="PM")
                hksj = pool(studies_for(name), "MD", "random", tau2_method="PM", ci_method="hksj")
                self.assertAlmostEqual(hksj.se, wald.se, places=9)

    def test_hksj_interval_is_wider_on_bcg(self):
        wald = pool(studies_for("bcg_log_rr"), "MD", "random")
        hksj = pool(studies_for("bcg_log_rr"), "MD", "random", ci_method="hksj")
        self.assertLess(hksj.ci_low, wald.ci_low)
        self.assertGreater(hksj.ci_high, wald.ci_high)

    def test_wald_results_carry_no_t_degrees_of_freedom(self):
        self.assertIsNone(pool(studies_for("bcg_log_rr"), "MD", "random").df)

    def test_unknown_interval_method_is_refused(self):
        with self.assertRaises(DataError):
            pool(studies_for("bcg_log_rr"), "MD", "random", ci_method="profile")


class TestPredictionInterval(unittest.TestCase):
    """Higgins, Thompson and Spiegelhalter (2009): t with k - 2 df."""

    def test_against_reference(self):
        for name, entry in REF["pooling"].items():
            for method in METHODS:
                ref = entry["methods"][method].get("prediction_interval")
                if ref is None:
                    continue
                with self.subTest(dataset=name, method=method):
                    result = pool(studies_for(name), "MD", "random", tau2_method=method)
                    self.assertAlmostEqual(result.pi_low, ref[0], places=7)
                    self.assertAlmostEqual(result.pi_high, ref[1], places=7)

    def test_needs_three_studies(self):
        result = pool(studies_for("two_studies"), "MD", "random")
        self.assertIsNone(result.pi_low)
        self.assertIsNone(result.pi_high)

    def test_not_reported_for_a_fixed_effect_model(self):
        result = pool(studies_for("bcg_log_rr"), "MD", "fixed")
        self.assertIsNone(result.pi_low)

    def test_reported_on_the_ratio_scale_for_ratio_measures(self):
        log_scale = pool(studies_for("bcg_log_rr"), "MD", "random")
        ratio = pool(studies_for("bcg_log_rr"), "RR", "random")
        import math
        self.assertAlmostEqual(ratio.pi_low, math.exp(log_scale.pi_low), places=12)
        self.assertAlmostEqual(ratio.pi_high, math.exp(log_scale.pi_high), places=12)

    def test_contains_the_confidence_interval(self):
        result = pool(studies_for("bcg_log_rr"), "MD", "random")
        self.assertLessEqual(result.pi_low, result.ci_low)
        self.assertGreaterEqual(result.pi_high, result.ci_high)


class TestMethodsAreDeclaredOnTheAnalysis(unittest.TestCase):
    """A review's own method choice must flow through every calculation."""

    def _meta(self, **kwargs) -> MetaAnalysis:
        params = dict(id="m", measure="MD", model="random",
                      studies=studies_for("continuous_md"))
        params.update(kwargs)
        return MetaAnalysis(**params)

    def test_defaults(self):
        ma = self._meta()
        self.assertEqual(ma.tau2_method, "DL")
        self.assertEqual(ma.ci_method, "wald")

    def test_invalid_values_are_refused_with_the_options(self):
        with self.assertRaises(DataError) as ctx:
            self._meta(tau2_method="bayes")
        self.assertIn("PM", str(ctx.exception))
        with self.assertRaises(DataError) as ctx:
            self._meta(ci_method="bootstrap")
        self.assertIn("hksj", str(ctx.exception))

    def test_pool_meta_uses_the_declared_methods(self):
        result = pool_meta(self._meta(tau2_method="REML", ci_method="hksj"))
        ref = REF["pooling"]["continuous_md"]["methods"]["REML"]
        self.assertAlmostEqual(result.tau_squared, ref["tau2"], places=7)
        self.assertAlmostEqual(result.ci_low, ref["hksj"]["ci"][0], places=7)

    def test_analyse_uses_the_declared_methods(self):
        studies = studies_for("continuous_md")
        studies[0].retracted = True
        impact = analyse(self._meta(studies=studies, tau2_method="PM"))
        assert impact.original is not None and impact.recalculated is not None
        self.assertEqual(impact.original.tau2_method, "PM")
        self.assertEqual(impact.recalculated.tau2_method, "PM")

    def test_leave_one_out_uses_the_declared_methods(self):
        for result in leave_one_out(self._meta(tau2_method="REML")).values():
            self.assertEqual(result.tau2_method, "REML")

    def test_gate_reproduces_a_reml_review_only_under_reml(self):
        """The point of method matching: the gate compares like with like."""
        ref = REF["pooling"]["continuous_md"]["methods"]["REML"]
        published = dict(
            reported_estimate=round(ref["estimate"], 4),
            reported_ci_low=round(ref["wald_ci"][0], 4),
            reported_ci_high=round(ref["wald_ci"][1], 4),
        )
        as_reml = self._meta(tau2_method="REML", **published)
        self.assertIs(check_gate(as_reml).state, GateState.REPRODUCED)
        as_dl = self._meta(tau2_method="DL", **published)
        self.assertIs(check_gate(as_dl).state, GateState.FAILED)

    def test_methods_load_from_json(self):
        payload = json.loads((DATA_DIR / "bcg_colditz_1994.json").read_text(encoding="utf-8"))
        payload["tau2_method"] = "REML"
        payload["ci_method"] = "hksj"
        tmp = Path(tempfile.mkdtemp()) / "reml.json"
        tmp.write_text(json.dumps(payload), encoding="utf-8")
        ma = load(tmp)[0]
        self.assertEqual((ma.tau2_method, ma.ci_method), ("REML", "hksj"))

    def test_json_output_reports_the_methods_and_prediction_interval(self):
        _, out, _ = run_cli("check", str(DATA_DIR / "bcg_colditz_1994.json"), "--json")
        original = json.loads(out)["results"][0]["original"]
        self.assertEqual(original["tau2_method"], "DL")
        self.assertEqual(original["ci_method"], "wald")
        self.assertIsNotNone(original["pi_low"])
        self.assertIsNotNone(original["pi_high"])

    def test_text_report_names_the_methods(self):
        _, out, _ = run_cli("check", str(DATA_DIR / "bcg_colditz_1994.json"), "--no-color")
        self.assertIn("DerSimonian-Laird", out)
        self.assertIn("95% PI", out)


if __name__ == "__main__":
    unittest.main()
