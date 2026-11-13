"""Mantel-Haenszel and Peto pooling of 2x2 tables, as RevMan computes them.

Expected values come from three independent places:

  - Stata's metan on the BCG trials, as pinned to four decimals by metafor's
    own test suite (metafor 5.2-1, tests/testthat/
    test_misc_metan_vs_rma.mh_with_dat.bcg.r and
    test_misc_metan_vs_rma.peto_with_dat.bcg.r);
  - statsmodels' StratifiedTable, frozen in tests/fixtures/
    reference_values.json, on raw tables and on tables given RevMan's
    zero-cell correction;
  - algebraic identities: with one study, Mantel-Haenszel is that study.

The formulas are Deeks JJ, Higgins JPT, Statistical algorithms in Review
Manager (Cochrane, 2022): equations 1 to 6 for Mantel-Haenszel, 9 and 10 for
Peto, heterogeneity about the Mantel-Haenszel estimate with inverse-variance
weights, and DerSimonian-Laird random effects from that statistic.
"""

from __future__ import annotations

import json
import math
import tempfile
import unittest
from pathlib import Path

from remeta import GateState, MetaAnalysis, Study, analyse, check_gate, load, pool, pool_meta
from remeta.impact import leave_one_out
from remeta.model import DataError
from remeta.stats import effect_size
from tests.helpers import reference, run_cli

REF = reference()
MH_REF = REF["mantel_haenszel"]


def studies(tables) -> list[Study]:
    return [
        Study(id=f"s{i}", events_treat=a, total_treat=a + b,
              events_control=c, total_control=c + d)
        for i, (a, b, c, d) in enumerate(tables)
    ]


BCG = studies(MH_REF["bcg"]["tables"])
SMALL = studies(MH_REF["small_with_zero"]["tables"])


def printed(value: float, reference_value: float, places: int) -> None:
    """Assert agreement to the precision the reference was printed at."""
    if abs(value - reference_value) > 0.5 * 10 ** -places + 1e-12:
        raise AssertionError(f"{value!r} != {reference_value} to {places} decimals")


class TestMantelHaenszelAgainstStata(unittest.TestCase):
    """metan on BCG: the values metafor's tests hold both programs to."""

    def test_odds_ratio(self):
        r = pool(BCG, "OR", "fixed", pooling="MH")
        printed(r.estimate_log, -0.4734, 4)
        printed(math.log(r.ci_low), -0.5538, 4)
        printed(math.log(r.ci_high), -0.3930, 4)
        printed(r.estimate_log / r.se, -11.5444, 4)
        printed(r.q, 163.9426, 4)
        printed(r.estimate, 0.6229, 4)
        printed(r.ci_low, 0.5748, 4)
        printed(r.ci_high, 0.6750, 4)

    def test_risk_ratio(self):
        r = pool(BCG, "RR", "fixed", pooling="MH")
        printed(r.estimate_log, -0.4537, 4)
        printed(math.log(r.ci_low), -0.5308, 4)
        printed(math.log(r.ci_high), -0.3766, 4)
        printed(r.estimate_log / r.se, -11.5338, 4)
        printed(r.q, 152.5676, 4)
        printed(r.estimate, 0.6353, 4)

    def test_risk_difference(self):
        """RevMan's equation 6 is the Greenland-Robins (1985) variance.

        metan uses the same one, giving z = 11.56; metafor uses Sato,
        Greenland and Robins (1989) and gets 11.47, which is why only the
        estimate, z and Q are pinned here.
        """
        r = pool(BCG, "RD", "fixed", pooling="MH")
        printed(r.estimate, -0.0033, 4)
        printed(r.estimate / r.se, -11.56, 2)
        printed(r.q, 386.7759, 4)


class TestMantelHaenszelAgainstStatsmodels(unittest.TestCase):
    def test_odds_ratio_on_bcg(self):
        ref = MH_REF["bcg"]["or"]
        r = pool(BCG, "OR", "fixed", pooling="MH")
        self.assertAlmostEqual(r.estimate, ref["estimate"], places=10)
        self.assertAlmostEqual(r.se, ref["log_se"], places=10)
        self.assertAlmostEqual(r.ci_low, ref["ci"][0], places=9)
        self.assertAlmostEqual(r.ci_high, ref["ci"][1], places=9)

    def test_risk_ratio_on_bcg(self):
        r = pool(BCG, "RR", "fixed", pooling="MH")
        self.assertAlmostEqual(r.estimate, MH_REF["bcg"]["rr"]["estimate"], places=10)

    def test_zero_cell_studies_get_revmans_correction(self):
        """RevMan and metan add 0.5 to every cell of a zero-cell study first."""
        ref = MH_REF["small_with_zero"]["zero_cell_corrected"]
        r = pool(SMALL, "OR", "fixed", pooling="MH")
        self.assertAlmostEqual(r.estimate, ref["or"]["estimate"], places=10)
        self.assertAlmostEqual(r.se, ref["or"]["log_se"], places=10)
        rr = pool(SMALL, "RR", "fixed", pooling="MH")
        self.assertAlmostEqual(rr.estimate, ref["rr"]["estimate"], places=10)

    def test_the_correction_changes_the_answer(self):
        """The raw-count result is a different number, so the test above has teeth."""
        raw = MH_REF["small_with_zero"]["or"]["estimate"]
        r = pool(SMALL, "OR", "fixed", pooling="MH")
        self.assertGreater(abs(r.estimate - raw), 0.005)


class TestSingleStudyIdentities(unittest.TestCase):
    """With one study, each Mantel-Haenszel variance reduces to the study's own.

    Robins-Breslow-Greenland becomes Woolf's, Greenland-Robins becomes Katz's,
    and the risk difference variance becomes ab/n1^3 + cd/n2^3.
    """

    def test_each_measure(self):
        one = [Study(id="x", events_treat=12, total_treat=80,
                     events_control=20, total_control=75)]
        for measure in ("OR", "RR", "RD"):
            with self.subTest(measure=measure):
                yi, vi = effect_size(one[0], measure)
                r = pool(one, measure, "fixed", pooling="MH")
                self.assertAlmostEqual(r.estimate_log, yi, places=12)
                self.assertAlmostEqual(r.se, math.sqrt(vi), places=12)


class TestMantelHaenszelDetails(unittest.TestCase):
    def test_weights_are_mantel_haenszel_weights(self):
        """RevMan's forest plot weights: b c / N for an odds ratio."""
        r = pool(BCG, "OR", "fixed", pooling="MH")
        raw = {s.id: (s.total_treat - s.events_treat) * s.events_control
               / (s.total_treat + s.total_control) for s in BCG}
        total = sum(raw.values())
        for sid, w in raw.items():
            self.assertAlmostEqual(r.weights[sid], 100 * w / total, places=10)

    def test_heterogeneity_is_about_the_mh_estimate(self):
        r = pool(BCG, "RR", "fixed", pooling="MH")
        effects = [effect_size(s, "RR") for s in BCG]
        q = sum((y - r.estimate_log) ** 2 / v for y, v in effects)
        self.assertAlmostEqual(r.q, q, places=9)
        self.assertAlmostEqual(r.i_squared, max(0.0, (q - 12) / q) * 100, places=9)

    def test_double_zero_and_all_events_studies_are_excluded(self):
        rows = BCG + [
            Study(id="dz", events_treat=0, total_treat=40, events_control=0, total_control=40),
            Study(id="full", events_treat=30, total_treat=30, events_control=25, total_control=25),
        ]
        r = pool(rows, "OR", "fixed", pooling="MH")
        self.assertEqual(set(r.excluded), {"dz", "full"})
        self.assertEqual(r.k, 13)
        self.assertAlmostEqual(r.estimate, pool(BCG, "OR", "fixed", pooling="MH").estimate, places=12)

    def test_study_without_a_table_is_refused(self):
        rows = BCG[:3] + [Study(id="effect", yi=-0.2, vi=0.04)]
        with self.assertRaises(DataError) as ctx:
            pool(rows, "OR", "fixed", pooling="MH")
        self.assertIn("2x2 table", str(ctx.exception))
        self.assertIn("effect", str(ctx.exception))

    def test_measures_mh_cannot_pool_are_refused(self):
        for measure in ("HR", "IRR", "MD", "SMD"):
            with self.subTest(measure=measure):
                with self.assertRaises(DataError):
                    pool(BCG, measure, "fixed", pooling="MH")


class TestMantelHaenszelRandomEffects(unittest.TestCase):
    """RevMan's "M-H, Random": DerSimonian-Laird with the Mantel-Haenszel Q.

    "For binary data, either Q_IV or Q_MH may be taken. Both are implemented
    in RevMan (and this is the only difference between random-effects methods
    under 'Mantel-Haenszel' and 'inverse-variance' options)."
    """

    def test_tau_squared_and_estimate(self):
        for measure in ("OR", "RR", "RD"):
            with self.subTest(measure=measure):
                fixed = pool(BCG, measure, "fixed", pooling="MH")
                effects = [effect_size(s, measure) for s in BCG]
                w = [1 / v for _, v in effects]
                c = sum(w) - sum(x * x for x in w) / sum(w)
                tau2 = max(0.0, (fixed.q - 12) / c)
                w_star = [1 / (v + tau2) for _, v in effects]
                theta = sum(wi * y for wi, (y, _) in zip(w_star, effects)) / sum(w_star)
                r = pool(BCG, measure, "random", pooling="MH")
                self.assertAlmostEqual(r.tau_squared, tau2, places=12)
                self.assertAlmostEqual(r.estimate_log, theta, places=12)
                self.assertAlmostEqual(r.se, math.sqrt(1 / sum(w_star)), places=12)
                self.assertAlmostEqual(r.q, fixed.q, places=12)
                self.assertIsNotNone(r.pi_low)

    def test_only_dersimonian_laird_with_a_wald_interval(self):
        """RevMan documents no other combination, so ReMeta does not invent one."""
        with self.assertRaises(DataError) as ctx:
            pool(BCG, "OR", "random", tau2_method="REML", pooling="MH")
        self.assertIn("DL", str(ctx.exception))
        with self.assertRaises(DataError):
            pool(BCG, "OR", "random", ci_method="hksj", pooling="MH")
        with self.assertRaises(DataError):
            pool(BCG, "OR", "fixed", ci_method="hksj", pooling="MH")


class TestPeto(unittest.TestCase):
    def test_against_stata(self):
        r = pool(BCG, "OR", "fixed", pooling="Peto")
        printed(r.estimate_log, -0.4744, 4)
        printed(math.log(r.ci_low), -0.5541, 4)
        printed(math.log(r.ci_high), -0.3948, 4)
        printed(r.estimate_log / r.se, -11.6689, 4)
        printed(r.q, 167.7302, 4)
        printed(r.estimate, 0.6222, 4)
        printed(r.ci_low, 0.5746, 4)
        printed(r.ci_high, 0.6738, 4)

    def test_single_study_is_o_minus_e_over_v(self):
        a, b, c, d = 12, 68, 20, 55
        n1, n2 = a + b, c + d
        n = n1 + n2
        z = a - n1 * (a + c) / n
        v = n1 * n2 * (a + c) * (b + d) / (n * n * (n - 1))
        one = [Study(id="x", events_treat=a, total_treat=n1, events_control=c, total_control=n2)]
        r = pool(one, "OR", "fixed", pooling="Peto")
        self.assertAlmostEqual(r.estimate_log, z / v, places=12)
        self.assertAlmostEqual(r.se, 1 / math.sqrt(v), places=12)

    def test_zero_cells_need_no_correction(self):
        """O - E and V are finite with a zero cell, so the counts are used as given."""
        a, b, c, d = 0, 30, 4, 26
        n1, n2 = a + b, c + d
        n = n1 + n2
        z = a - n1 * (a + c) / n
        v = n1 * n2 * (a + c) * (b + d) / (n * n * (n - 1))
        one = [Study(id="x", events_treat=a, total_treat=n1, events_control=c, total_control=n2)]
        self.assertAlmostEqual(pool(one, "OR", "fixed", pooling="Peto").estimate_log, z / v, places=12)

    def test_weights_are_the_hypergeometric_variances(self):
        r = pool(BCG, "OR", "fixed", pooling="Peto")
        def var(s):
            a, n1, c, n2 = s.events_treat, s.total_treat, s.events_control, s.total_control
            n = n1 + n2
            return n1 * n2 * (a + c) * (n - a - c) / (n * n * (n - 1))
        total = sum(var(s) for s in BCG)
        for s in BCG:
            self.assertAlmostEqual(r.weights[s.id], 100 * var(s) / total, places=10)

    def test_no_information_studies_are_excluded(self):
        rows = BCG + [Study(id="dz", events_treat=0, total_treat=40, events_control=0, total_control=40)]
        r = pool(rows, "OR", "fixed", pooling="Peto")
        self.assertIn("dz", r.excluded)
        with self.assertRaises(DataError):
            pool(rows, "OR", "fixed", pooling="Peto", include_double_zero=True)

    def test_only_a_fixed_effect_odds_ratio(self):
        with self.assertRaises(DataError) as ctx:
            pool(BCG, "OR", "random", pooling="Peto")
        self.assertIn("fixed", str(ctx.exception))
        with self.assertRaises(DataError):
            pool(BCG, "RR", "fixed", pooling="Peto")


class TestPoolingIsDeclaredOnTheAnalysis(unittest.TestCase):
    def _meta(self, **kwargs) -> MetaAnalysis:
        params = dict(id="m", measure="OR", model="fixed", studies=studies(MH_REF["bcg"]["tables"]))
        params.update(kwargs)
        return MetaAnalysis(**params)

    def test_default_is_inverse_variance(self):
        self.assertEqual(self._meta().pooling, "IV")
        self.assertEqual(pool_meta(self._meta()).pooling, "IV")

    def test_invalid_values_are_refused_with_the_options(self):
        with self.assertRaises(DataError) as ctx:
            self._meta(pooling="exact")
        self.assertIn("MH", str(ctx.exception))

    def test_incompatible_choices_are_refused_when_loading(self):
        for kwargs in (dict(pooling="Peto", model="random"),
                       dict(pooling="Peto", measure="RR"),
                       dict(pooling="MH", measure="HR"),
                       dict(pooling="MH", model="random", tau2_method="PM")):
            with self.subTest(**kwargs):
                with self.assertRaises(DataError):
                    self._meta(**kwargs)

    def test_a_study_without_a_table_is_refused_when_loading(self):
        rows = studies(MH_REF["bcg"]["tables"])[:3] + [Study(id="effect", yi=-0.2, vi=0.04)]
        with self.assertRaises(DataError):
            self._meta(pooling="MH", studies=rows)

    def test_analyse_and_leave_one_out_use_the_declared_pooling(self):
        rows = studies(MH_REF["bcg"]["tables"])
        rows[0].retracted = True
        impact = analyse(self._meta(pooling="MH", studies=rows))
        assert impact.original is not None and impact.recalculated is not None
        self.assertEqual(impact.original.pooling, "MH")
        self.assertEqual(impact.recalculated.pooling, "MH")
        for result in leave_one_out(self._meta(pooling="Peto")).values():
            self.assertEqual(result.pooling, "Peto")

    def test_gate_reproduces_an_mh_review_only_under_mh(self):
        r = pool(BCG, "OR", "fixed", pooling="MH")
        published = dict(reported_estimate=round(r.estimate, 2),
                         reported_ci_low=round(r.ci_low, 2),
                         reported_ci_high=round(r.ci_high, 2))
        self.assertIs(check_gate(self._meta(pooling="MH", **published)).state, GateState.REPRODUCED)
        self.assertIs(check_gate(self._meta(pooling="IV", **published)).state, GateState.FAILED)

    def test_loads_from_json_and_reports_the_method(self):
        payload = {
            "id": "mh", "measure": "RR", "model": "random", "pooling": "MH",
            "studies": [
                {"id": s.id, "events_treat": s.events_treat, "total_treat": s.total_treat,
                 "events_control": s.events_control, "total_control": s.total_control}
                for s in studies(MH_REF["bcg"]["tables"])
            ],
        }
        tmp = Path(tempfile.mkdtemp()) / "mh.json"
        tmp.write_text(json.dumps(payload), encoding="utf-8")
        self.assertEqual(load(tmp)[0].pooling, "MH")
        _, out, _ = run_cli("check", str(tmp), "--no-color")
        self.assertIn("Mantel-Haenszel", out)
        _, out, _ = run_cli("check", str(tmp), "--json")
        self.assertEqual(json.loads(out)["results"][0]["original"]["pooling"], "MH")


if __name__ == "__main__":
    unittest.main()
