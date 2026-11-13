"""Distribution functions, against scipy's frozen reference values.

Student-t is needed for Hartung-Knapp-Sidik-Jonkman intervals and for
prediction intervals. ReMeta implements it from the regularised incomplete
beta function so the package stays standard library only.
"""

from __future__ import annotations

import unittest

from remeta.distributions import chi2_sf, norm_quantile, norm_sf, t_cdf, t_quantile, t_sf
from tests.helpers import reference

REF = reference()


class TestStudentT(unittest.TestCase):
    def test_quantiles_match_scipy(self):
        for row in REF["distributions"]["t_quantile"]:
            with self.subTest(df=row["df"], confidence=row["confidence"]):
                self.assertAlmostEqual(
                    t_quantile(row["confidence"], row["df"]), row["value"], places=8
                )

    def test_survival_matches_scipy(self):
        for row in REF["distributions"]["t_sf"]:
            with self.subTest(df=row["df"], x=row["x"]):
                self.assertAlmostEqual(t_sf(row["x"], row["df"]), row["value"], places=10)

    def test_known_values_from_the_specification(self):
        """t(0.975) at df 1, 5 and 30, as the Phase 0 brief lists them."""
        self.assertAlmostEqual(t_quantile(0.95, 1), 12.7062, places=4)
        self.assertAlmostEqual(t_quantile(0.95, 5), 2.5706, places=4)
        self.assertAlmostEqual(t_quantile(0.95, 30), 2.0423, places=4)

    def test_cdf_is_symmetric(self):
        for df in (1, 3, 12):
            for x in (0.3, 1.7, 4.0):
                with self.subTest(df=df, x=x):
                    self.assertAlmostEqual(t_cdf(-x, df) + t_cdf(x, df), 1.0, places=12)

    def test_cdf_at_zero_is_one_half(self):
        for df in (1, 2, 10, 100):
            self.assertAlmostEqual(t_cdf(0.0, df), 0.5, places=12)

    def test_large_df_approaches_the_normal(self):
        self.assertAlmostEqual(t_quantile(0.95, 100000), norm_quantile(0.95), places=4)

    def test_invalid_arguments_are_refused(self):
        with self.assertRaises(ValueError):
            t_quantile(0.95, 0)
        with self.assertRaises(ValueError):
            t_quantile(1.5, 5)
        with self.assertRaises(ValueError):
            t_sf(1.0, -2)


class TestNormalAndChiSquare(unittest.TestCase):
    def test_normal_quantile(self):
        self.assertAlmostEqual(norm_quantile(0.95), REF["z_975"], places=12)

    def test_normal_survival(self):
        self.assertAlmostEqual(norm_sf(0.0), 0.5, places=15)
        self.assertAlmostEqual(norm_sf(REF["z_975"]), 0.025, places=12)

    def test_chi_square_survival_matches_scipy(self):
        for row in REF["distributions"]["chi2_sf"]:
            with self.subTest(df=row["df"], q=row["q"]):
                expected = row["value"]
                got = chi2_sf(row["q"], row["df"])
                if expected < 1e-12:
                    self.assertLess(got, 1e-12)
                else:
                    self.assertAlmostEqual(got / expected, 1.0, places=8)


if __name__ == "__main__":
    unittest.main()
