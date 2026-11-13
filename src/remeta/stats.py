"""Meta-analysis statistics.

Implements the standard Cochrane/RevMan estimators:

  - effect sizes from 2x2 tables (log RR, log OR, RD), person-time (log
    IRR), group means (MD, SMD) or a printed estimate with its interval
  - inverse-variance fixed-effect pooling
  - random-effects pooling with DerSimonian-Laird (the default), REML, ML or
    Paule-Mandel tau-squared (see estimators.py)
  - Wald or Hartung-Knapp-Sidik-Jonkman intervals, and prediction intervals
  - Cochran's Q, I-squared, tau-squared

The default is deliberately the *conventional* method, DerSimonian-Laird with
a Wald interval, rather than a better modern one. ReMeta's question is "what
would this published review have concluded without the retracted study", so
it must reproduce the method the review actually used. Silently using a
better estimator would change the answer for reasons unrelated to the
retraction, which is the one thing this tool must never do. The alternatives
exist so a review that used them can be reproduced, and are chosen
explicitly on the analysis.

References:
  DerSimonian R, Laird N. Meta-analysis in clinical trials. Control Clin
  Trials. 1986;7(3):177-188.
  Higgins JPT, Thompson SG. Quantifying heterogeneity in a meta-analysis.
  Stat Med. 2002;21(11):1539-1558.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from decimal import Decimal

from .distributions import chi2_sf, norm_quantile, norm_sf, t_quantile, t_sf
from .estimators import estimate_tau2
from .model import (
    CI_METHODS,
    COUNT_MEASURES,
    MEAN_MEASURES,
    MEANS_FIELDS,
    SMD_METHODS,
    TAU2_METHODS,
    RATE_MEASURES,
    RATIO_MEASURES,
    TABLE_MEASURES,
    DataError,
    DoubleZeroError,
    MetaAnalysis,
    Study,
    check_pooling,
)

# Standard normal quantile for a 95% interval. RevMan uses the normal
# approximation for pooled estimates, so we do too.
Z_95 = 1.959963984540054


def _norm_sf(x: float) -> float:
    """Upper tail of the standard normal distribution."""
    return norm_sf(x)


def z_quantile(confidence: float) -> float:
    """Two-sided critical value of the standard normal."""
    return norm_quantile(confidence)


def effect_size(
    study: Study,
    measure: str,
    correction: float = 0.5,
    include_double_zero: bool = False,
    smd_method: str = "revman5",
) -> tuple[float, float]:
    """Return (yi, vi) for a study on the analysis scale.

    Ratio measures are returned in log space, which is where pooling happens.
    A continuity correction is applied only when a cell is zero, matching
    RevMan's default behaviour.

    A study with no events in either arm, or with the event in every
    participant of both arms, raises DoubleZeroError unless
    `include_double_zero` is set: it carries no information about the
    contrast, and correcting it would hand it a weight it has not earned.

    `smd_method` chooses the standardised mean difference convention when a
    study gives group means: "revman5" (the default), "metafor" or "cohen".
    """
    if study.has_effect:
        assert study.yi is not None and study.vi is not None
        return study.yi, study.vi

    if study.has_interval:
        return _interval_effect(study, measure)

    if measure in MEAN_MEASURES:
        if study.has_means:
            return _means_effect(study, measure, smd_method)
        raise DataError(
            f"study {study.id!r}: a {measure} needs group means "
            f"({', '.join(MEANS_FIELDS)}), the published {measure} with its "
            f"confidence interval ('estimate', 'ci_low', 'ci_high'), or a "
            f"precomputed 'yi' with its variance 'vi'"
        )

    if study.has_means and not (study.has_table or study.has_person_time):
        raise DataError(
            f"study {study.id!r}: group means and SDs give a mean difference "
            f"(MD) or a standardised mean difference (SMD), not a {measure}. "
            f"Give the published {measure} with its confidence interval "
            f"instead ('estimate', 'ci_low', 'ci_high')."
        )

    if measure not in COUNT_MEASURES:
        raise DataError(
            f"study {study.id!r}: a {measure} cannot be derived from counts "
            f"(only {', '.join(sorted(COUNT_MEASURES))} can). Give the "
            f"published {measure} with its confidence interval ('estimate', "
            f"'ci_low', 'ci_high'), or 'yi' on the log scale with its "
            f"variance 'vi'."
        )

    if measure in RATE_MEASURES:
        return _rate_effect(study, measure, correction, include_double_zero)

    if not study.has_table:
        raise DataError(
            f"study {study.id!r}: {measure} needs a 2x2 table "
            f"(events and totals for both arms); none was supplied"
        )
    _, yi, vi = _table_effect(study, measure, correction, include_double_zero)
    return yi, vi


Cells = tuple[float, float, float, float]


def _table_effect(
    study: Study,
    measure: str,
    correction: float = 0.5,
    include_double_zero: bool = False,
) -> tuple[Cells, float, float]:
    """(cells, yi, vi) from a 2x2 table, for RR, OR or RD.

    `cells` are the counts (a, b, c, d) the effect was computed from, after
    any continuity correction, so Mantel-Haenszel pooling can use exactly
    the counts each study's own effect uses.
    """
    a = float(study.events_treat)  # type: ignore[arg-type]
    n1 = float(study.total_treat)  # type: ignore[arg-type]
    c = float(study.events_control)  # type: ignore[arg-type]
    n2 = float(study.total_control)  # type: ignore[arg-type]
    b = n1 - a
    d = n2 - c

    double_zero = a == 0 and c == 0
    # The mirror image: every participant in both arms had the event. RevMan
    # treats both cases as undefined for odds and risk ratios ("except when
    # ai = ci = 0 or bi = di = 0"), and metafor's drop00 drops both.
    all_events = b == 0 and d == 0
    # Only read when one of the two holds.
    why = "no events in either arm" if double_zero else "every participant in both arms had the event"

    if measure == "RD":
        if double_zero or all_events:
            # The point estimate is defined and equal to zero, but its
            # variance is exactly zero, so no inverse-variance weight exists.
            # There is nothing to include, which is why include_double_zero
            # does not rescue this case.
            raise DoubleZeroError(
                f"study {study.id!r}: {why}, so its risk difference has zero "
                f"variance and cannot be given an inverse-variance weight"
            )
        if (a == 0 or b == 0) and (c == 0 or d == 0):
            # One arm with no events, the other with all: the variance below
            # would be zero. RevMan adds 0.5 to every cell "where zeros cause
            # problems with computation of effects or standard errors". A
            # single zero cell leaves the variance positive and takes nothing.
            a, b, c, d = a + correction, b + correction, c + correction, d + correction
            n1, n2 = a + b, c + d
        p1, p2 = a / n1, c / n2
        yi = p1 - p2
        vi = p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2
        if vi <= 0:
            raise DataError(f"study {study.id!r}: non-positive variance ({vi})")
        return (a, b, c, d), yi, vi

    if (double_zero or all_events) and not include_double_zero:
        raise DoubleZeroError(
            f"study {study.id!r}: {why}, so it carries no information "
            f"about a {measure}"
        )

    if min(a, b, c, d) == 0:
        a, b, c, d = a + correction, b + correction, c + correction, d + correction
        n1, n2 = a + b, c + d

    if measure == "RR":
        if a <= 0 or c <= 0:
            raise DataError(f"study {study.id!r}: cannot compute a risk ratio from these counts")
        yi = math.log((a / n1) / (c / n2))
        vi = 1 / a - 1 / n1 + 1 / c - 1 / n2
    else:  # OR
        if min(a, b, c, d) <= 0:
            raise DataError(f"study {study.id!r}: cannot compute an odds ratio from these counts")
        yi = math.log((a * d) / (b * c))
        vi = 1 / a + 1 / b + 1 / c + 1 / d

    if vi <= 0:
        raise DataError(f"study {study.id!r}: non-positive variance ({vi})")
    return (a, b, c, d), yi, vi


def _rate_effect(
    study: Study,
    measure: str,
    correction: float,
    include_double_zero: bool,
) -> tuple[float, float]:
    """Log incidence rate ratio from event counts and person-time at risk.

    log IRR = log((a / PT1) / (c / PT2)),  var = 1/a + 1/c

    The variance depends only on the event counts, which is why person-time
    appears in the estimate but not in its variance.
    """
    if not study.has_person_time:
        raise DataError(
            f"study {study.id!r}: an incidence rate ratio is a ratio of rates, "
            f"so it needs person-time at risk in each arm "
            f"('person_time_treat' and 'person_time_control'), not participant "
            f"totals. Supply person-time, or give the published log rate ratio "
            f"as 'yi' with its variance 'vi'."
        )

    a = float(study.events_treat)  # type: ignore[arg-type]
    c = float(study.events_control)  # type: ignore[arg-type]
    pt1 = float(study.person_time_treat)  # type: ignore[arg-type]
    pt2 = float(study.person_time_control)  # type: ignore[arg-type]

    if a == 0 and c == 0 and not include_double_zero:
        raise DoubleZeroError(
            f"study {study.id!r}: no events in either arm, so it carries no "
            f"information about a {measure}"
        )

    if a == 0 or c == 0:
        a, c = a + correction, c + correction

    yi = math.log((a / pt1) / (c / pt2))
    vi = 1 / a + 1 / c
    if vi <= 0:
        raise DataError(f"study {study.id!r}: non-positive variance ({vi})")
    return yi, vi


def _interval_effect(study: Study, measure: str) -> tuple[float, float]:
    """(yi, vi) from a printed estimate and its confidence interval.

    A Wald interval is estimate +/- z * SE on the analysis scale, so the
    standard error is the interval's width over 2z: on the log scale for
    ratio measures, on the natural scale otherwise. The estimate itself is
    used as printed, not the interval's midpoint.
    """
    est, low, high = study.estimate, study.ci_low, study.ci_high
    assert est is not None and low is not None and high is not None
    if measure in RATIO_MEASURES:
        if min(est, low, high) <= 0:
            raise DataError(
                f"study {study.id!r}: a {measure} and its confidence bounds must "
                f"be positive, got {est:g} [{low:g}, {high:g}]. If these are "
                f"already on the log scale, give the estimate as 'yi' with its "
                f"variance 'vi' instead."
            )
        est, low, high = math.log(est), math.log(low), math.log(high)
    se = (high - low) / (2 * norm_quantile(study.ci_level))
    return est, se * se


def _half_unit(value: float) -> float:
    """Half a unit in the last digit of `value` as it was written.

    The shortest repr that round-trips a float is the decimal a reader typed
    into JSON or CSV, so its last digit gives the precision the number was
    printed to. A whole number counts as printed without decimals. Trailing
    zeros are lost in parsing, which can only make this larger than the
    truth, never smaller.
    """
    if value == int(value):
        return 0.5
    exponent = Decimal(repr(value)).as_tuple().exponent
    assert isinstance(exponent, int)
    return 0.5 * 10.0 ** exponent


def _rounding_slack(value: float, on_log_scale: bool) -> float:
    """How far rounding to the printed digits can move `value` on the analysis scale."""
    unit = _half_unit(value)
    if not on_log_scale:
        return unit
    if value <= unit:
        return math.inf
    return math.log(value / (value - unit))


def interval_warning(study: Study, measure: str) -> str | None:
    """Flag a printed estimate that sits off-centre in its own interval.

    On the analysis scale a Wald interval is symmetric about its estimate.
    Rounding each printed number moves it a little, and this allows the most
    that rounding to the printed digits could move it. An offset beyond that
    means the row was mistyped, or the paper's interval was not a Wald
    interval (an exact or profile-likelihood one, say), in which case the
    variance taken from its width is only approximate. Either way it is worth
    a look, so it is reported rather than refused: the reproduction gate
    decides whether it matters.
    """
    if study.has_effect or not study.has_interval:
        return None
    est, low, high = study.estimate, study.ci_low, study.ci_high
    assert est is not None and low is not None and high is not None
    on_log = measure in RATIO_MEASURES
    if on_log and min(est, low, high) <= 0:
        return None
    to_scale = math.log if on_log else (lambda x: x)
    offset = abs(to_scale(est) - (to_scale(low) + to_scale(high)) / 2)
    allowed = (
        _rounding_slack(est, on_log)
        + (_rounding_slack(low, on_log) + _rounding_slack(high, on_log)) / 2
    )
    if offset <= allowed + 1e-12 * max(1.0, abs(to_scale(est))):
        return None
    scale = "log" if on_log else "natural"
    return (
        f"estimate {est:g} is off-centre in its interval [{low:g}, {high:g}] "
        f"on the {scale} scale, by more than rounding to the printed digits "
        f"explains; check the row was copied correctly (its variance is taken "
        f"from the interval's width)"
    )


def _means_effect(study: Study, measure: str, smd_method: str) -> tuple[float, float]:
    """MD or SMD from per-arm means, standard deviations and sizes.

    MD:  m1 - m2, variance sd1^2/n1 + sd2^2/n2.

    SMD: d = (m1 - m2) / s_pooled, with s_pooled the pooled within-group SD
    on n1 + n2 - 2 degrees of freedom, then, with N = n1 + n2:

      revman5  g = J d, J = 1 - 3 / (4N - 9),
               var = N / (n1 n2) + g^2 / (2 (N - 3.94))   (RevMan 5)
      metafor  g = J d, J = Gamma(df/2) / (sqrt(df/2) Gamma((df - 1)/2)),
               var = 1/n1 + 1/n2 + g^2 / (2N)              (metafor "SMD")
      cohen    d,  var = N / (n1 n2) + d^2 / (2N)          (Borenstein 2009)
    """
    m1, s1, n1 = study.mean_treat, study.sd_treat, study.n_treat
    m2, s2, n2 = study.mean_control, study.sd_control, study.n_control
    assert None not in (m1, s1, n1, m2, s2, n2)
    m1, s1, m2, s2 = float(m1), float(s1), float(m2), float(s2)  # type: ignore[arg-type]
    n1, n2 = int(n1), int(n2)  # type: ignore[arg-type]
    if measure == "MD":
        return m1 - m2, s1 * s1 / n1 + s2 * s2 / n2

    if smd_method not in SMD_METHODS:
        raise DataError(
            f"unknown smd_method {smd_method!r}; use one of {', '.join(SMD_METHODS)}"
        )
    df = n1 + n2 - 2
    total = n1 + n2
    pooled_sd = math.sqrt(((n1 - 1) * s1 * s1 + (n2 - 1) * s2 * s2) / df)
    d = (m1 - m2) / pooled_sd
    if smd_method == "revman5":
        g = (1 - 3 / (4 * total - 9)) * d
        return g, total / (n1 * n2) + g * g / (2 * (total - 3.94))
    if smd_method == "metafor":
        j = math.exp(math.lgamma(df / 2) - 0.5 * math.log(df / 2) - math.lgamma((df - 1) / 2))
        g = j * d
        return g, 1 / n1 + 1 / n2 + g * g / (2 * total)
    return d, total / (n1 * n2) + d * d / (2 * total)


@dataclass
class PooledResult:
    """The result of pooling a set of studies."""

    estimate: float          # on the reporting scale (exponentiated for ratios)
    ci_low: float
    ci_high: float
    estimate_log: float      # on the analysis scale
    se: float
    p_value: float
    k: int                   # number of studies pooled
    tau_squared: float
    q: float
    q_df: int
    q_p_value: float
    i_squared: float
    model: str
    weights: dict[str, float]  # percentage weight per study id
    confidence: float = 0.95
    # Study id -> why it was left out of this pooled estimate. A silently
    # dropped row would be as misleading as a silently wrong one.
    excluded: dict[str, str] = field(default_factory=dict)
    tau2_method: str = "DL"
    ci_method: str = "wald"
    # Degrees of freedom of the t distribution behind the interval and the
    # p-value, under Hartung-Knapp-Sidik-Jonkman; None for a Wald interval.
    df: int | None = None
    # Prediction interval for the effect in a new study (Higgins, Thompson
    # and Spiegelhalter 2009), on the reporting scale. Random effects with at
    # least three studies only.
    pi_low: float | None = None
    pi_high: float | None = None
    # Study id -> something about its input worth checking, such as an
    # estimate off-centre in its own interval. The study is still pooled.
    warnings: dict[str, str] = field(default_factory=dict)
    smd_method: str = "revman5"
    # "IV" (inverse variance), "MH" (Mantel-Haenszel) or "Peto".
    pooling: str = "IV"

    @property
    def significant(self) -> bool:
        """Whether the pooled estimate is significant at the 0.05 level."""
        return self.p_value < 0.05

    def favours(self, null: float) -> str:
        """Which side of the null the point estimate falls on."""
        if self.estimate < null:
            return "below-null"
        if self.estimate > null:
            return "above-null"
        return "null"


def _q_p_value(q: float, df: int) -> float:
    """Upper tail of chi-square with df degrees of freedom."""
    return chi2_sf(q, df)


def pool(
    studies: list[Study],
    measure: str,
    model: str = "random",
    confidence: float = 0.95,
    include_double_zero: bool = False,
    tau2_method: str = "DL",
    ci_method: str = "wald",
    smd_method: str = "revman5",
    pooling: str = "IV",
) -> PooledResult:
    """Pool studies into a single estimate.

    `model` is "random" or "fixed". Under random effects, `tau2_method`
    chooses the between-study variance estimator: "DL" (DerSimonian-Laird,
    the default), "REML", "ML" or "PM" (Paule-Mandel). tau-squared, Q and
    I-squared are reported for both models; under the fixed model they
    describe the heterogeneity without being used for weighting.

    `ci_method` is "wald" (normal, the default) or "hksj"
    (Hartung-Knapp-Sidik-Jonkman: a rescaled standard error with t on k - 1
    degrees of freedom, which also governs the p-value).

    `smd_method` is the standardised mean difference convention for studies
    given as group means: "revman5" (the default), "metafor" or "cohen".

    `pooling` is "IV" (inverse variance, the default), "MH" (Mantel-Haenszel,
    for OR, RR and RD from 2x2 tables) or "Peto" (fixed-effect odds ratio),
    computed as RevMan documents them; see stratified.py.

    Studies with no events in either arm, or with events in every participant
    of both arms, are dropped by default and listed in
    `PooledResult.excluded`. Set `include_double_zero` to pool them under a
    continuity correction instead, which is what some meta-analysis software
    does and what reproducing such software requires.

    Inputs worth a second look, such as an estimate off-centre in its own
    interval, are pooled as given and listed in `PooledResult.warnings`.
    """
    if len(studies) < 1:
        raise DataError("cannot pool an empty set of studies")
    if model not in ("random", "fixed"):
        raise DataError(f"unknown model {model!r}; use 'random' or 'fixed'")
    if tau2_method not in TAU2_METHODS:
        raise DataError(
            f"unknown tau2_method {tau2_method!r}; use one of {', '.join(TAU2_METHODS)}"
        )
    if ci_method not in CI_METHODS:
        raise DataError(
            f"unknown ci_method {ci_method!r}; use one of {', '.join(CI_METHODS)}"
        )
    if smd_method not in SMD_METHODS:
        raise DataError(
            f"unknown smd_method {smd_method!r}; use one of {', '.join(SMD_METHODS)}"
        )
    check_pooling(pooling, measure, model, tau2_method, ci_method)

    if pooling != "IV":
        from .stratified import pool_stratified

        return pool_stratified(studies, measure, model, confidence,
                               include_double_zero, pooling)

    pairs: list[tuple[str, float, float]] = []
    excluded: dict[str, str] = {}
    warnings: dict[str, str] = {}
    for study in studies:
        try:
            pairs.append((study.id, *effect_size(
                study, measure, include_double_zero=include_double_zero,
                smd_method=smd_method,
            )))
            warning = interval_warning(study, measure)
            if warning is not None:
                warnings[study.id] = warning
        except DoubleZeroError as exc:
            if include_double_zero:
                # The caller asked for these studies and this one still
                # cannot be pooled, so the problem is real, not a policy.
                raise
            excluded[study.id] = str(exc).split(": ", 1)[-1]

    if not pairs:
        raise_nothing_left(excluded)

    return pool_effects(
        [p[0] for p in pairs], [p[1] for p in pairs], [p[2] for p in pairs],
        measure, model=model, confidence=confidence, tau2_method=tau2_method,
        ci_method=ci_method, excluded=excluded, warnings=warnings,
        smd_method=smd_method,
    )


def raise_nothing_left(excluded: dict[str, str]) -> None:
    """Every study was excluded: say which and why."""
    reasons = "; ".join(f"{sid} ({why})" for sid, why in excluded.items())
    raise DataError(
        f"no studies left to pool after excluding {len(excluded)} that "
        f"carry no information about the contrast: {reasons}"
    )


def tau2_from_q(q: float, v: list[float]) -> float:
    """DerSimonian-Laird's moment estimate from a given Q, truncated at zero.

    Separate from estimators.tau2_dl because RevMan's Mantel-Haenszel random
    effects use the Mantel-Haenszel Q, not the inverse-variance one.
    """
    df = len(v) - 1
    w = [1.0 / vi for vi in v]
    sum_w = sum(w)
    c = sum_w - sum(wi * wi for wi in w) / sum_w
    return max(0.0, (q - df) / c) if df > 0 and c > 0 else 0.0


def wald_interval(theta: float, se: float, confidence: float) -> tuple[float, float, float]:
    """(low, high, two-sided p) for a normal-theory interval on the analysis scale."""
    crit = Z_95 if abs(confidence - 0.95) < 1e-12 else z_quantile(confidence)
    p = 2 * _norm_sf(abs(theta / se)) if se > 0 else 1.0
    return theta - crit * se, theta + crit * se, p


def heterogeneity(q: float, df: int) -> tuple[float, float]:
    """(I-squared in percent, p-value of Q) for Cochran's Q on df degrees of freedom.

    I-squared as Higgins and Thompson define it, from Q, which is the formula
    in RevMan's documentation (Deeks and Higgins 2022). metafor computes it
    from tau-squared instead; the two agree under DerSimonian-Laird.
    """
    if df <= 0:
        return 0.0, 1.0
    i2 = max(0.0, (q - df) / q) * 100 if q > 0 else 0.0
    return i2, _q_p_value(q, df)


def pool_effects(
    ids: list[str],
    y: list[float],
    v: list[float],
    measure: str,
    *,
    model: str,
    confidence: float,
    tau2_method: str,
    ci_method: str,
    excluded: dict[str, str],
    warnings: dict[str, str],
    smd_method: str = "revman5",
    q: float | None = None,
    tau2: float | None = None,
    pooling: str = "IV",
) -> PooledResult:
    """Inverse-variance pooling of effects already on the analysis scale.

    `q` and `tau2` override the heterogeneity statistic and the between-study
    variance. RevMan's Mantel-Haenszel random effects pass both, computed
    from the Mantel-Haenszel Q; everything after that is this computation.
    """
    k = len(y)

    # --- Fixed-effect pass. Needed regardless: Q is defined against it. ---
    w = [1.0 / vi for vi in v]
    sum_w = sum(w)
    theta_fe = sum(wi * yi for wi, yi in zip(w, y)) / sum_w
    if q is None:
        q = sum(wi * (yi - theta_fe) ** 2 for wi, yi in zip(w, y))
    df = k - 1
    i2, q_p = heterogeneity(q, df)
    if df <= 0:
        tau2 = 0.0
    elif tau2 is None:
        tau2 = estimate_tau2(y, v, tau2_method)

    # Random effects add tau-squared to every study's variance; fixed effects
    # weight by within-study variance alone.
    w_star = [1.0 / (vi + tau2) for vi in v] if model == "random" else w

    sum_w_star = sum(w_star)
    theta = sum(wi * yi for wi, yi in zip(w_star, y)) / sum_w_star
    se_wald = math.sqrt(1.0 / sum_w_star)

    t_df: int | None = None
    if ci_method == "wald":
        se = se_wald
        lo_log, hi_log, p = wald_interval(theta, se, confidence)
    else:
        if k < 2:
            raise DataError(
                "the Hartung-Knapp-Sidik-Jonkman interval needs at least 2 "
                "studies; use ci_method 'wald'"
            )
        t_df = k - 1
        scale = sum(wi * (yi - theta) ** 2 for wi, yi in zip(w_star, y)) / t_df
        se = math.sqrt(scale / sum_w_star)
        crit = t_quantile(confidence, t_df)
        if se > 0:
            p = 2 * t_sf(abs(theta / se), t_df)
        else:
            p = 1.0 if theta == 0 else 0.0
        lo_log, hi_log = theta - crit * se, theta + crit * se

    transform = reporting_scale(measure)

    pi_low = pi_high = None
    if model == "random" and k >= 3:
        # Higgins, Thompson and Spiegelhalter (2009): t on k - 2 df, with the
        # random-effects standard error of the mean, not the HKSJ one.
        half = t_quantile(confidence, k - 2) * math.sqrt(tau2 + se_wald ** 2)
        pi_low, pi_high = transform(theta - half), transform(theta + half)

    return PooledResult(
        estimate=transform(theta),
        ci_low=transform(lo_log),
        ci_high=transform(hi_log),
        estimate_log=theta,
        se=se,
        p_value=p,
        k=k,
        tau_squared=tau2,
        q=q,
        q_df=df,
        q_p_value=q_p,
        i_squared=i2,
        model=model,
        weights={sid: 100.0 * wi / sum_w_star for sid, wi in zip(ids, w_star)},
        confidence=confidence,
        excluded=excluded,
        tau2_method=tau2_method,
        ci_method=ci_method,
        df=t_df,
        pi_low=pi_low,
        pi_high=pi_high,
        warnings=warnings,
        smd_method=smd_method,
        pooling=pooling,
    )


def reporting_scale(measure: str):
    """exp for ratio measures, which are pooled on the log scale; identity otherwise."""
    return math.exp if measure in RATIO_MEASURES else (lambda x: x)


def pool_meta(
    ma: MetaAnalysis,
    studies: list[Study] | None = None,
    include_double_zero: bool | None = None,
) -> PooledResult:
    """Pool a MetaAnalysis using its own declared measure, model and methods.

    `include_double_zero` overrides the analysis's own setting when given.
    """
    return pool(
        ma.studies if studies is None else studies,
        measure=ma.measure,
        model=ma.model,
        include_double_zero=(
            ma.include_double_zero if include_double_zero is None else include_double_zero
        ),
        tau2_method=ma.tau2_method,
        ci_method=ma.ci_method,
        smd_method=ma.smd_method,
        pooling=ma.pooling,
    )
