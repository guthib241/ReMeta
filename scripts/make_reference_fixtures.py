#!/usr/bin/env python3
"""Generate the frozen reference values ReMeta's statistics are tested against.

ReMeta itself is standard library only. This script is not: it computes
every reference value with independent code from numpy, scipy and
statsmodels, and writes them to tests/fixtures/reference_values.json. The
test suite then checks ReMeta against those frozen numbers on every commit,
with no scientific Python installed.

Where each reference comes from, so nothing is a test of ReMeta against
itself:

  t and chi-square distributions   scipy.stats
  DerSimonian-Laird, Paule-Mandel  statsmodels.stats.meta_analysis
  Hartung-Knapp-Sidik-Jonkman      statsmodels ("random effect wls", use_t)
  REML and ML                      direct numerical maximisation of the
                                   (restricted) log-likelihood with scipy,
                                   then polished by a bracketing root-finder
                                   on the score; both differ from ReMeta's
                                   fixed-point iteration
  prediction intervals             scipy t quantiles, Higgins et al. 2009
  SMD, RevMan 5 convention         statsmodels effectsize_smd
  SMD, exact small-sample factor   scipy.special.gammaln
  Mantel-Haenszel odds ratio       statsmodels StratifiedTable, with the
                                   Robins-Breslow-Greenland standard error
  Mantel-Haenszel risk ratio       statsmodels StratifiedTable (estimate)

Run it in a throwaway environment, never in the package's own:

    python -m venv /tmp/remeta-ref
    /tmp/remeta-ref/bin/pip install numpy scipy statsmodels
    /tmp/remeta-ref/bin/python scripts/make_reference_fixtures.py

The versions used are recorded in the output file.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import scipy
import statsmodels
from scipy import stats
from scipy.optimize import brentq, minimize_scalar
from scipy.special import gammaln
from statsmodels.stats.contingency_tables import StratifiedTable
from statsmodels.stats.meta_analysis import combine_effects, effectsize_smd

OUT = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "reference_values.json"
Z = stats.norm.ppf(0.975)

BCG = [
    ("Aronson 1948", 4, 123, 11, 139),
    ("Ferguson & Simes 1949", 6, 306, 29, 303),
    ("Rosenthal 1960", 3, 231, 11, 220),
    ("Hart & Sutherland 1977", 62, 13598, 248, 12867),
    ("Frimodt-Moller 1973", 33, 5069, 47, 5808),
    ("Stein & Aronson 1953", 180, 1541, 372, 1451),
    ("Vandiviere 1973", 8, 2545, 10, 629),
    ("TPT Madras 1980", 505, 88391, 499, 88391),
    ("Coetzee & Berjak 1968", 29, 7499, 45, 7277),
    ("Rosenthal 1961", 17, 1716, 65, 1665),
    ("Comstock 1974", 186, 50634, 141, 27338),
    ("Comstock & Webster 1969", 5, 2498, 3, 2341),
    ("Comstock 1976", 27, 16913, 29, 17854),
]


def bcg_log_rr():
    y = [math.log((a / n1) / (c / n2)) for _, a, n1, c, n2 in BCG]
    v = [1 / a - 1 / n1 + 1 / c - 1 / n2 for _, a, n1, c, n2 in BCG]
    return y, v


def seeded_dataset():
    rng = np.random.default_rng(20260913)
    k = 15
    v = rng.uniform(0.01, 0.2, k)
    theta = rng.normal(0.3, 0.4, k)
    y = theta + rng.normal(0, np.sqrt(v))
    return [round(float(x), 6) for x in y], [round(float(x), 6) for x in v]


DATASETS = {
    "bcg_log_rr": bcg_log_rr(),
    "homogeneous": ([0.50, 0.52, 0.48, 0.51], [0.04, 0.05, 0.03, 0.06]),
    "two_studies": ([-0.20, -0.18], [0.03, 0.035]),
    "three_heterogeneous": ([-1.2, 0.15, 0.20], [0.01, 0.02, 0.02]),
    "continuous_md": ([2.1, 3.4, -0.5, 1.8, 4.2, 2.9], [0.8, 1.1, 0.9, 0.5, 1.6, 0.7]),
    "seeded_k15": seeded_dataset(),
}


# --------------------------------------------------------------------------
# tau-squared, by method
# --------------------------------------------------------------------------

def tau2_statsmodels(y, v, method):
    """tau-squared from statsmodels, truncated at zero.

    statsmodels reports DerSimonian-Laird's raw moment estimate, which goes
    negative on homogeneous data. The standard estimator, as RevMan and
    metafor define it, is max(0, raw). That is a definitional difference, not
    an error in either, and it is recorded in docs/VALIDATION.md.
    """
    kwds = {"atol": 1e-14, "maxiter": 1000} if method == "iterated" else {}
    raw = float(combine_effects(np.array(y), np.array(v), method_re=method, **kwds).tau2)
    return max(0.0, raw)


def tau2_likelihood(y, v, restricted):
    """REML or ML tau-squared, in two independent steps.

    First, direct maximisation of the log-likelihood with a bounded scalar
    optimiser. That locates the optimum without using any derivative, but
    optimising by function value only pins it to about the square root of
    machine precision, roughly 1e-8 here.

    Then, Brent's bracketing root-finder on the analytical score polishes it
    to full precision. The two must agree to 1e-6, which independently checks
    the score's derivation against the likelihood itself.

    A 60-digit check on the three_heterogeneous ML case showed why the second
    step is needed: the optimiser alone was off by 5.4e-9, enough to fail a
    seven-decimal comparison once a t quantile on one degree of freedom
    multiplies it by twelve.
    """
    y, v = np.asarray(y), np.asarray(v)

    def nll(t2):
        w = 1 / (v + t2)
        mu = (w * y).sum() / w.sum()
        out = 0.5 * (np.log(v + t2).sum() + (w * (y - mu) ** 2).sum())
        if restricted:
            out += 0.5 * np.log(w.sum())
        return out

    def score(t2):
        w = 1 / (v + t2)
        mu = (w * y).sum() / w.sum()
        out = w.sum() - (w ** 2 * (y - mu) ** 2).sum()
        if restricted:
            out -= (w ** 2).sum() / w.sum()
        return 0.5 * out

    upper = max(10.0, 10 * float(np.var(y)) + 10 * float(v.max()))
    r = minimize_scalar(nll, bounds=(0.0, upper), method="bounded",
                        options={"xatol": 1e-13, "maxiter": 5000})
    rough = float(r.x)
    # On the boundary the likelihood is maximised at zero.
    if nll(0.0) <= nll(rough) or score(0.0) >= 0:
        return 0.0
    low, high = rough / 2, rough * 2
    while score(low) > 0:
        low /= 2
    while score(high) < 0:
        high *= 2
    precise = brentq(score, low, high, xtol=1e-16, rtol=4 * np.finfo(float).eps, maxiter=500)
    assert abs(precise - rough) < 1e-6, (precise, rough)
    return float(precise)


def summarise(y, v, t2):
    y, v = np.asarray(y), np.asarray(v)
    k = len(y)
    w = 1 / (v + t2)
    est = float((w * y).sum() / w.sum())
    se = float(math.sqrt(1 / w.sum()))
    out = {
        "tau2": t2,
        "estimate": est,
        "se": se,
        "wald_ci": [est - Z * se, est + Z * se],
    }
    # Hartung-Knapp-Sidik-Jonkman, computed here from its definition; the
    # statsmodels cross-check below confirms the definition for DL and PM.
    if k >= 2:
        q_scale = float((w * (y - est) ** 2).sum() / (k - 1))
        se_hk = math.sqrt(q_scale / w.sum())
        t_crit = float(stats.t.ppf(0.975, k - 1))
        out["hksj"] = {
            "se": se_hk,
            "ci": [est - t_crit * se_hk, est + t_crit * se_hk],
            "p_value": float(2 * stats.t.sf(abs(est / se_hk), k - 1)),
            "df": k - 1,
        }
    if k >= 3:
        t_pi = float(stats.t.ppf(0.975, k - 2))
        half = t_pi * math.sqrt(t2 + se ** 2)
        out["prediction_interval"] = [est - half, est + half]
    return out


def pooling_fixtures():
    result = {}
    for name, (y, v) in DATASETS.items():
        entry = {"y": list(y), "v": list(v), "methods": {}}
        taus = {
            "DL": tau2_statsmodels(y, v, "chi2"),
            "PM": tau2_statsmodels(y, v, "iterated"),
            "REML": tau2_likelihood(y, v, restricted=True),
            "ML": tau2_likelihood(y, v, restricted=False),
        }
        for method, t2 in taus.items():
            entry["methods"][method] = summarise(y, v, t2)

        # Independent cross-check of DL and PM, including the HKSJ interval,
        # straight from statsmodels' own pooled output.
        for method, sm_name in (("DL", "chi2"), ("PM", "iterated")):
            kwds = {"atol": 1e-14, "maxiter": 1000} if sm_name == "iterated" else {}
            r = combine_effects(np.array(y), np.array(v), method_re=sm_name, **kwds)
            ref = entry["methods"][method]
            # With tau-squared truncated to zero, random effects collapses to
            # fixed effect, so compare against statsmodels' fixed-effect rows.
            row = "random effect" if r.tau2 > 0 else "fixed effect"
            frame = r.summary_frame()
            assert abs(frame.loc[row, "eff"] - ref["estimate"]) < 1e-9, (name, method)
            assert abs(frame.loc[row, "sd_eff"] - ref["se"]) < 1e-9, (name, method)
            if len(y) >= 2:
                wls_t = r.summary_frame(use_t=True).loc[row + " wls"]
                ref["hksj"]["statsmodels_se"] = float(wls_t["sd_eff"])
                ref["hksj"]["statsmodels_ci"] = [float(wls_t["ci_low"]), float(wls_t["ci_upp"])]
        # Fixed effect, for completeness.
        w = 1 / np.asarray(v)
        fe = float((w * np.asarray(y)).sum() / w.sum())
        entry["fixed"] = {"estimate": fe, "se": float(math.sqrt(1 / w.sum()))}
        result[name] = entry
    return result


# --------------------------------------------------------------------------
# distributions
# --------------------------------------------------------------------------

def distribution_fixtures():
    t_quantiles = []
    for df in (1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 30, 50, 100, 1000):
        for conf in (0.80, 0.90, 0.95, 0.99):
            t_quantiles.append({
                "df": df, "confidence": conf,
                "value": float(stats.t.ppf((1 + conf) / 2, df)),
            })
    t_sf = []
    for df in (1, 2, 5, 12, 30):
        for x in (0.0, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0):
            t_sf.append({"df": df, "x": x, "value": float(stats.t.sf(x, df))})
    chi2_sf = []
    for df in (1, 2, 5, 12):
        for q in (0.5, 5.0, 20.0, 152.233):
            chi2_sf.append({"df": df, "q": q, "value": float(stats.chi2.sf(q, df))})
    return {"t_quantile": t_quantiles, "t_sf": t_sf, "chi2_sf": chi2_sf}


# --------------------------------------------------------------------------
# standardised mean differences
# --------------------------------------------------------------------------

SMD_ROWS = [
    # mean1, sd1, n1, mean2, sd2, n2
    (10.0, 2.0, 20, 8.0, 2.5, 22),
    (5.5, 1.2, 8, 5.9, 1.1, 9),
    (120.0, 30.0, 150, 110.0, 28.0, 148),
    (-3.0, 4.0, 12, 0.0, 5.0, 11),
    (0.42, 0.10, 40, 0.38, 0.12, 35),
]


def smd_fixtures():
    rows = []
    for m1, s1, n1, m2, s2, n2 in SMD_ROWS:
        g_rm, v_rm = effectsize_smd(m1, s1, n1, m2, s2, n2)
        df = n1 + n2 - 2
        s_pooled = math.sqrt(((n1 - 1) * s1 ** 2 + (n2 - 1) * s2 ** 2) / df)
        d = (m1 - m2) / s_pooled
        j_exact = math.exp(gammaln(df / 2) - 0.5 * math.log(df / 2) - gammaln((df - 1) / 2))
        g_mf = j_exact * d
        v_mf = 1 / n1 + 1 / n2 + g_mf ** 2 / (2 * (n1 + n2))
        rows.append({
            "mean_treat": m1, "sd_treat": s1, "n_treat": n1,
            "mean_control": m2, "sd_control": s2, "n_control": n2,
            "revman5": {"yi": float(g_rm), "vi": float(v_rm)},
            "metafor": {"yi": g_mf, "vi": v_mf, "j": j_exact},
            "cohen_d": d,
        })
    return rows


# --------------------------------------------------------------------------
# Mantel-Haenszel
# --------------------------------------------------------------------------

MH_SETS = {
    "bcg": [(a, n1 - a, c, n2 - c) for _, a, n1, c, n2 in BCG],
    "small_with_zero": [(0, 30, 4, 26), (3, 47, 7, 43), (5, 95, 9, 91), (2, 18, 2, 18)],
}


def _stratified(tables):
    """statsmodels' Mantel-Haenszel odds ratio (RBG SE) and risk ratio."""
    # statsmodels wants one 2x2 table per stratum: rows = arm
    # (treatment, control), columns = (event, no event).
    arr = np.array([[[a, b], [c, d]] for a, b, c, d in tables], dtype=float)
    st = StratifiedTable(np.transpose(arr, (1, 2, 0)))
    ci = st.oddsratio_pooled_confint(alpha=0.05)
    return {
        "or": {
            "estimate": float(st.oddsratio_pooled),
            "log_se": float(st.logodds_pooled_se),
            "ci": [float(ci[0]), float(ci[1])],
        },
        "rr": {"estimate": float(st.riskratio_pooled)},
    }


def mh_fixtures():
    """Mantel-Haenszel on raw counts, and with RevMan's zero-cell handling.

    statsmodels pools the counts as given. RevMan and Stata's metan add 0.5
    to every cell of a study with a zero cell before the Mantel-Haenszel
    computation (as metafor's rma.mh source notes), so the second variant
    feeds statsmodels those corrected tables. The correction is one line;
    the pooling is statsmodels'.
    """
    out = {}
    for name, tables in MH_SETS.items():
        corrected = [
            tuple(x + 0.5 for x in t) if min(t) == 0 else tuple(float(x) for x in t)
            for t in tables
        ]
        out[name] = {
            "tables": [list(map(int, t)) for t in tables],
            **_stratified(tables),
            "zero_cell_corrected": _stratified(corrected),
        }
    return out


def main() -> int:
    payload = {
        "generated_by": "scripts/make_reference_fixtures.py",
        "versions": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "statsmodels": statsmodels.__version__,
        },
        "z_975": float(Z),
        "distributions": distribution_fixtures(),
        "pooling": pooling_fixtures(),
        "smd": smd_fixtures(),
        "mantel_haenszel": mh_fixtures(),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {OUT.relative_to(OUT.parents[2])}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
