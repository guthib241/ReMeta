"""Mantel-Haenszel and Peto pooling of 2x2 tables, as RevMan computes them.

Many Cochrane forest plots are headed "M-H, Fixed", "M-H, Random" or
"Peto". A review pooled that way does not reproduce under inverse-variance
weights, so ReMeta implements the methods exactly as RevMan documents them:

  Deeks JJ, Higgins JPT, on behalf of the Cochrane Statistical Methods
  Group. Statistical algorithms in Review Manager. Cochrane, May 2022
  (and the August 2010 edition for RevMan 5).

Mantel-Haenszel (equations 1 to 6):
  OR  weight b c / N; log OR_MH = log(R / S), R = sum a d / N,
      S = sum b c / N; Robins-Breslow-Greenland standard error.
  RR  weight c n1 / N; Greenland-Robins standard error.
  RD  weight n1 n2 / N; Greenland-Robins (1985) standard error.
  Heterogeneity: Q about the Mantel-Haenszel estimate, with each study's
  inverse-variance weight; I-squared from Q.
  Random effects ("M-H, Random"): DerSimonian-Laird tau-squared from that
  Q, then inverse-variance random-effects weights. RevMan: "this is the only
  difference between random-effects methods under 'Mantel-Haenszel' and
  'inverse-variance' options".

Peto (equations 9 and 10): log OR = sum (O - E) / sum V, with V the
hypergeometric variance; fixed effect only.

Zero cells. Each study enters the Mantel-Haenszel sums with exactly the
counts its own effect is computed from: for an odds or risk ratio, a study
with a zero cell has 0.5 added to every cell first, which is what RevMan and
Stata's metan do (metafor's rma.mh source notes "Stata/RevMan add 1/2 by
default for only0 studies"); a risk difference uses the counts as given.
Peto's O - E and V are finite with zero cells, so Peto uses the counts as
given. Studies with no events in either arm, or the event in every
participant of both arms, are excluded, as RevMan treats them as undefined.
"""

from __future__ import annotations

import math

from .model import DataError, DoubleZeroError, Study
from .stats import (
    PooledResult,
    _table_effect,
    heterogeneity,
    pool_effects,
    raise_nothing_left,
    reporting_scale,
    tau2_from_q,
    wald_interval,
)


def _no_table(study: Study, method: str) -> DataError:
    return DataError(
        f"study {study.id!r}: {method} pooling works on 2x2 tables, and this "
        f"study has none. Give its counts, or use pooling 'IV' (RevMan's "
        f"inverse variance) for effects given as estimates."
    )


def pool_stratified(
    studies: list[Study],
    measure: str,
    model: str,
    confidence: float,
    include_double_zero: bool,
    pooling: str,
) -> PooledResult:
    """Pool 2x2 tables by Mantel-Haenszel ("MH") or Peto ("Peto")."""
    if pooling == "MH":
        return _pool_mh(studies, measure, model, confidence, include_double_zero)
    return _pool_peto(studies, confidence, include_double_zero)


def _pool_mh(
    studies: list[Study],
    measure: str,
    model: str,
    confidence: float,
    include_double_zero: bool,
) -> PooledResult:
    ids: list[str] = []
    cells: list[tuple[float, float, float, float]] = []
    y: list[float] = []
    v: list[float] = []
    excluded: dict[str, str] = {}
    for study in studies:
        if not study.has_table:
            raise _no_table(study, "Mantel-Haenszel")
        try:
            used, yi, vi = _table_effect(study, measure, 0.5, include_double_zero)
        except DoubleZeroError as exc:
            if include_double_zero:
                raise
            excluded[study.id] = str(exc).split(": ", 1)[-1]
            continue
        ids.append(study.id)
        cells.append(used)
        y.append(yi)
        v.append(vi)
    if not ids:
        raise_nothing_left(excluded)

    if measure == "OR":
        theta, variance, weights = _mh_odds_ratio(cells)
    elif measure == "RR":
        theta, variance, weights = _mh_risk_ratio(cells)
    else:
        theta, variance, weights = _mh_risk_difference(cells)

    q = sum((yi - theta) ** 2 / vi for yi, vi in zip(y, v))
    tau2 = tau2_from_q(q, v)

    if model == "random":
        return pool_effects(
            ids, y, v, measure, model="random", confidence=confidence,
            tau2_method="DL", ci_method="wald", excluded=excluded, warnings={},
            q=q, tau2=tau2, pooling="MH",
        )

    se = math.sqrt(variance)
    low, high, p = wald_interval(theta, se, confidence)
    df = len(ids) - 1
    i2, q_p = heterogeneity(q, df)
    transform = reporting_scale(measure)
    total = sum(weights)
    return PooledResult(
        estimate=transform(theta),
        ci_low=transform(low),
        ci_high=transform(high),
        estimate_log=theta,
        se=se,
        p_value=p,
        k=len(ids),
        tau_squared=tau2,
        q=q,
        q_df=df,
        q_p_value=q_p,
        i_squared=i2,
        model="fixed",
        weights={sid: 100.0 * w / total for sid, w in zip(ids, weights)},
        confidence=confidence,
        excluded=excluded,
        tau2_method="DL",
        ci_method="wald",
        pooling="MH",
    )


def _mh_odds_ratio(cells) -> tuple[float, float, list[float]]:
    """RevMan equations 1 and 2: Robins, Breslow and Greenland's variance."""
    r = s = e = f = g = h = 0.0
    weights = []
    for a, b, c, d in cells:
        n = a + b + c + d
        ad, bc = a * d / n, b * c / n
        r += ad
        s += bc
        e += (a + d) * ad / n
        f += (a + d) * bc / n
        g += (b + c) * ad / n
        h += (b + c) * bc / n
        weights.append(bc)
    theta = math.log(r / s)
    variance = 0.5 * (e / (r * r) + (f + g) / (r * s) + h / (s * s))
    return theta, variance, weights


def _mh_risk_ratio(cells) -> tuple[float, float, list[float]]:
    """RevMan equations 3 and 4: Greenland and Robins' variance."""
    r = s = p = 0.0
    weights = []
    for a, b, c, d in cells:
        n1, n2 = a + b, c + d
        n = n1 + n2
        r += a * n2 / n
        s += c * n1 / n
        p += (n1 * n2 * (a + c) - a * c * n) / (n * n)
        weights.append(c * n1 / n)
    return math.log(r / s), p / (r * s), weights


def _mh_risk_difference(cells) -> tuple[float, float, list[float]]:
    """RevMan equations 5 and 6: Greenland and Robins' (1985) variance."""
    num = j = k = 0.0
    weights = []
    for a, b, c, d in cells:
        n1, n2 = a + b, c + d
        n = n1 + n2
        w = n1 * n2 / n
        num += w * (a / n1 - c / n2)
        j += (a * b * n2 ** 3 + c * d * n1 ** 3) / (n1 * n2 * n * n)
        k += w
        weights.append(w)
    return num / k, j / (k * k), weights


def _pool_peto(
    studies: list[Study],
    confidence: float,
    include_double_zero: bool,
) -> PooledResult:
    """Peto's fixed-effect odds ratio, RevMan equations 9 and 10."""
    ids: list[str] = []
    z_values: list[float] = []
    variances: list[float] = []
    excluded: dict[str, str] = {}
    for study in studies:
        if not study.has_table:
            raise _no_table(study, "Peto")
        a = float(study.events_treat)  # type: ignore[arg-type]
        n1 = float(study.total_treat)  # type: ignore[arg-type]
        c = float(study.events_control)  # type: ignore[arg-type]
        n2 = float(study.total_control)  # type: ignore[arg-type]
        n = n1 + n2
        events, non_events = a + c, n - a - c
        if events == 0 or non_events == 0:
            why = ("no events in either arm" if events == 0
                   else "every participant in both arms had the event")
            if include_double_zero:
                raise DataError(
                    f"study {study.id!r}: {why}, so its Peto variance is zero "
                    f"and it cannot be included"
                )
            excluded[study.id] = f"{why}, so it carries no information about an OR"
            continue
        ids.append(study.id)
        z_values.append(a - n1 * events / n)
        variances.append(n1 * n2 * events * non_events / (n * n * (n - 1)))
    if not ids:
        raise_nothing_left(excluded)

    sum_v = sum(variances)
    theta = sum(z_values) / sum_v
    se = 1.0 / math.sqrt(sum_v)
    low, high, p = wald_interval(theta, se, confidence)

    # Heterogeneity about the Peto estimate, each study weighted by its V.
    q = sum(vi * (zi / vi - theta) ** 2 for zi, vi in zip(z_values, variances))
    df = len(ids) - 1
    i2, q_p = heterogeneity(q, df)
    # tau-squared is descriptive here (RevMan offers no Peto random effects):
    # the moment estimate from Q with the Peto weights.
    tau2 = tau2_from_q(q, [1.0 / vi for vi in variances])

    return PooledResult(
        estimate=math.exp(theta),
        ci_low=math.exp(low),
        ci_high=math.exp(high),
        estimate_log=theta,
        se=se,
        p_value=p,
        k=len(ids),
        tau_squared=tau2,
        q=q,
        q_df=df,
        q_p_value=q_p,
        i_squared=i2,
        model="fixed",
        weights={sid: 100.0 * vi / sum_v for sid, vi in zip(ids, variances)},
        confidence=confidence,
        excluded=excluded,
        tau2_method="DL",
        ci_method="wald",
        pooling="Peto",
    )
