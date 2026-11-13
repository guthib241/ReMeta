"""The method fingerprint: which methods reproduce a published result, and
does the verdict depend on which one the review used?

A methods section often does not say which tau-squared estimator, interval or
pooling method produced a forest plot, and programs differ in their
defaults. `fingerprint` runs every method ReMeta implements that the data
allow, keeps those that pass the reproduction gate, and compares their
verdicts.
"""

from __future__ import annotations

import dataclasses
import json
import math
import random
import tempfile
import unittest
from pathlib import Path

from remeta import MetaAnalysis, Severity, Study, analyse, load, pool
from remeta.fingerprint import FingerprintVerdict, candidate_methods, fingerprint
from remeta.model import DataError
from tests.helpers import EXAMPLES_DIR, reference, run_cli

REF = reference()

SIG_LOSS = EXAMPLES_DIR / "example-significance-loss.json"
UNVERIFIED = EXAMPLES_DIR / "example-unverified.json"
NO_PUBLISHED = EXAMPLES_DIR / "example-direction-reversal.json"

# Found by a seeded search (random.Random(11), fourth draw) over synthetic
# six-study analyses: the published values below, which are a DerSimonian-
# Laird random-effects result rounded to two decimals, reproduce under both
# DerSimonian-Laird and REML, and the two disagree about whether removing S1
# changes the conclusion. Not real trial data.
SENSITIVE_ROWS = [(-0.47, 0.115), (0.03, 0.01), (-0.67, 0.11),
                  (-0.38, 0.118), (-0.46, 0.018), (-0.21, 0.096)]


def sensitive() -> MetaAnalysis:
    studies = [Study(id=f"S{i + 1}", yi=y, vi=v, retracted=(i == 0))
               for i, (y, v) in enumerate(SENSITIVE_ROWS)]
    return MetaAnalysis(id="sensitive", measure="RR", studies=studies,
                        reported_estimate=0.74, reported_ci_low=0.56,
                        reported_ci_high=0.97)


def tables(measure: str, extra: list[Study] | None = None, **kwargs) -> MetaAnalysis:
    studies = [Study(id=f"s{i}", events_treat=a, total_treat=a + b,
                     events_control=c, total_control=c + d)
               for i, (a, b, c, d) in enumerate(REF["mantel_haenszel"]["bcg"]["tables"])]
    return MetaAnalysis(id="t", measure=measure, studies=studies + (extra or []), **kwargs)


class TestCandidateMethods(unittest.TestCase):
    def test_precomputed_effects_get_the_inverse_variance_methods(self):
        """Fixed effect, and random effects under four estimators by two intervals."""
        methods = candidate_methods(load(SIG_LOSS)[0])
        self.assertEqual(len(methods), 9)
        self.assertEqual({m.pooling for m in methods}, {"IV"})
        random_effects = [m for m in methods if m.model == "random"]
        self.assertEqual({(m.tau2_method, m.ci_method) for m in random_effects},
                         {(t, c) for t in ("DL", "REML", "ML", "PM") for c in ("wald", "hksj")})

    def test_tables_add_mantel_haenszel_and_peto(self):
        self.assertEqual(len(candidate_methods(tables("OR"))), 12)
        self.assertEqual(len(candidate_methods(tables("RR"))), 11)
        self.assertEqual(len(candidate_methods(tables("RD"))), 11)
        poolings = {m.pooling for m in candidate_methods(tables("OR"))}
        self.assertEqual(poolings, {"IV", "MH", "Peto"})

    def test_smd_from_means_tries_each_convention(self):
        rows = REF["smd"][:3]
        fields = ("mean_treat", "sd_treat", "n_treat", "mean_control", "sd_control", "n_control")
        studies = [Study(id=f"s{i}", **{f: r[f] for f in fields}) for i, r in enumerate(rows)]
        ma = MetaAnalysis(id="smd", measure="SMD", studies=studies)
        methods = candidate_methods(ma)
        self.assertEqual(len(methods), 27)
        self.assertEqual({m.smd_method for m in methods}, {"revman5", "metafor", "cohen"})

    def test_double_zero_studies_add_the_include_variants(self):
        dz = [Study(id="dz", events_treat=0, total_treat=40, events_control=0, total_control=40)]
        # Inverse variance and Mantel-Haenszel each with and without; Peto
        # cannot include one, and neither can a risk difference.
        self.assertEqual(len(candidate_methods(tables("OR", dz))), 9 * 2 + 2 * 2 + 1)
        self.assertEqual(len(candidate_methods(tables("RD", dz))), 11)

    def test_the_declared_method_is_always_a_candidate(self):
        ma = dataclasses.replace(load(SIG_LOSS)[0], model="fixed", ci_method="hksj")
        declared = [m for m in candidate_methods(ma) if m.declared]
        self.assertEqual(len(declared), 1)
        self.assertEqual((declared[0].model, declared[0].ci_method), ("fixed", "hksj"))


class TestVerdicts(unittest.TestCase):
    def test_every_attempt_agrees_with_running_that_method_directly(self):
        result = fingerprint(load(SIG_LOSS)[0])
        for attempt in result.attempts:
            with self.subTest(method=attempt.method):
                direct = analyse(attempt.method.apply(load(SIG_LOSS)[0]))
                self.assertEqual(attempt.reproduced, direct.gate.ok)
                self.assertIs(attempt.impact.severity, direct.severity)

    def test_the_declared_method_of_the_worked_example_reproduces(self):
        result = fingerprint(load(SIG_LOSS)[0])
        declared = [a for a in result.attempts if a.method.declared]
        self.assertEqual(len(declared), 1)
        self.assertTrue(declared[0].reproduced)

    def test_robust_when_every_reproducing_method_agrees(self):
        result = fingerprint(load(SIG_LOSS)[0])
        severities = {a.impact.severity for a in result.reproducing}
        self.assertEqual(len(severities), 1)
        self.assertIs(result.verdict, FingerprintVerdict.ROBUST)

    def test_method_sensitive_when_they_disagree(self):
        result = fingerprint(sensitive())
        self.assertIs(result.verdict, FingerprintVerdict.METHOD_SENSITIVE)
        severities = {a.impact.severity for a in result.reproducing}
        self.assertIn(Severity.SIGNIFICANCE, severities)
        self.assertIn(Severity.MINIMAL, severities)

    def test_the_shipped_example_is_method_sensitive(self):
        result = fingerprint(load(EXAMPLES_DIR / "example-method-sensitive.json")[0])
        self.assertIs(result.verdict, FingerprintVerdict.METHOD_SENSITIVE)
        self.assertTrue(result.declared.reproduced)

    def test_not_reproduced_when_no_method_reproduces(self):
        result = fingerprint(load(UNVERIFIED)[0])
        self.assertEqual(result.reproducing, [])
        self.assertIs(result.verdict, FingerprintVerdict.NOT_REPRODUCED)

    def test_unanchored_when_nothing_was_published(self):
        result = fingerprint(load(NO_PUBLISHED)[0])
        self.assertIs(result.verdict, FingerprintVerdict.UNANCHORED)

    def test_methods_the_data_cannot_support_are_not_tried(self):
        """A study without a table rules out Mantel-Haenszel and Peto; nothing else."""
        mixed = tables("OR", [Study(id="effect", yi=-0.3, vi=0.05)])
        result = fingerprint(mixed)
        self.assertNotIn("MH", {a.method.pooling for a in result.attempts})
        self.assertNotIn("Peto", {a.method.pooling for a in result.attempts})


class TestSyntheticRoundTrip(unittest.TestCase):
    """Generate, publish to two decimals, fingerprint: the truth must survive.

    Each analysis is pooled under a randomly chosen true method, its estimate
    and interval are rounded to two decimals as a journal would print them,
    and the fingerprint is run on the result. Rounding moves each value by
    at most 0.005, inside the gate's 0.01, so the true method must be among
    the reproducing ones every time. How many other methods also reproduce
    is the ambiguity that two-decimal reporting leaves.
    """

    def test_the_true_method_is_always_recovered(self):
        rng = random.Random(20261113)
        recovered = total = 0
        for index in range(150):
            measure = rng.choice(("OR", "RR", "MD"))
            k = rng.randint(3, 9)
            if measure == "MD":
                studies = [Study(id=f"s{i}", yi=rng.gauss(0.3, 0.4), vi=rng.uniform(0.01, 0.2),
                                 retracted=(i == 0)) for i in range(k)]
            else:
                studies = []
                for i in range(k):
                    n1, n2 = rng.randint(20, 200), rng.randint(20, 200)
                    p2 = rng.uniform(0.1, 0.5)
                    p1 = min(0.95, max(0.02, p2 * math.exp(rng.gauss(-0.3, 0.4))))
                    a = max(1, min(n1 - 1, round(n1 * p1)))
                    c = max(1, min(n2 - 1, round(n2 * p2)))
                    studies.append(Study(id=f"s{i}", events_treat=a, total_treat=n1,
                                         events_control=c, total_control=n2,
                                         retracted=(i == 0)))
            base = MetaAnalysis(id=f"syn{index}", measure=measure, studies=studies)
            truth = rng.choice(candidate_methods(base))
            try:
                published = pool(studies, measure, truth.model,
                                 tau2_method=truth.tau2_method, ci_method=truth.ci_method,
                                 pooling=truth.pooling)
            except DataError:
                continue
            ma = dataclasses.replace(
                base,
                reported_estimate=round(published.estimate, 2),
                reported_ci_low=round(published.ci_low, 2),
                reported_ci_high=round(published.ci_high, 2),
            )
            result = fingerprint(ma)
            total += 1
            if any(a.method.key == truth.key for a in result.reproducing):
                recovered += 1
        self.assertGreater(total, 140)
        self.assertEqual(recovered, total)


class TestCommandLine(unittest.TestCase):
    def test_text_report(self):
        code, out, _ = run_cli("fingerprint", str(SIG_LOSS), "--no-color")
        self.assertEqual(code, 0)
        self.assertIn("Fingerprint: ROBUST", out)
        self.assertIn("declared", out)
        self.assertIn("Hartung-Knapp", out)

    def test_method_sensitive_exits_one(self):
        payload = {
            "id": "sensitive", "measure": "RR", "reported_estimate": 0.74,
            "reported_ci_low": 0.56, "reported_ci_high": 0.97,
            "studies": [{"id": f"S{i + 1}", "yi": y, "vi": v, "retracted": i == 0}
                        for i, (y, v) in enumerate(SENSITIVE_ROWS)],
        }
        tmp = Path(tempfile.mkdtemp()) / "sensitive.json"
        tmp.write_text(json.dumps(payload), encoding="utf-8")
        code, out, _ = run_cli("fingerprint", str(tmp), "--no-color")
        self.assertEqual(code, 1)
        self.assertIn("METHOD-SENSITIVE", out)

    def test_not_reproduced_exits_three(self):
        code, _, _ = run_cli("fingerprint", str(UNVERIFIED), "--no-color")
        self.assertEqual(code, 3)

    def test_json(self):
        code, out, _ = run_cli("fingerprint", str(SIG_LOSS), "--json")
        self.assertEqual(code, 0)
        result = json.loads(out)["results"][0]
        self.assertEqual(result["verdict"], "robust")
        self.assertEqual(len(result["methods"]), 9)
        first = result["methods"][0]
        for key in ("model", "pooling", "tau2_method", "ci_method", "label",
                    "declared", "reproduced", "gate", "estimate", "ci_low",
                    "ci_high", "severity", "error"):
            self.assertIn(key, first)

    def test_help_lists_the_command(self):
        from remeta.cli import build_parser
        self.assertIn("fingerprint", build_parser().format_help())


if __name__ == "__main__":
    unittest.main()
