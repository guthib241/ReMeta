"""Between-study variance (tau-squared) estimators.

ReMeta's default is DerSimonian-Laird, the estimator most published reviews
used. The others exist so ReMeta can reproduce reviews that did not use it:
Cochrane's RevMan made REML its default for new random-effects analyses in
2024, metafor has always defaulted to REML, and the Cochrane Handbook
discusses Paule-Mandel as a recommended alternative. None of them changes
the default; a review's own method is declared on the analysis.

All four are tested against independent implementations, frozen in
tests/fixtures/reference_values.json: statsmodels for DerSimonian-Laird and
Paule-Mandel, direct numerical maximisation of the likelihood in scipy for
REML and ML.

References:
  DerSimonian R, Laird N. Meta-analysis in clinical trials. Control Clin
  Trials. 1986;7(3):177-188.
  Paule RC, Mandel J. Consensus values and weighting factors. J Res Natl Bur
  Stand. 1982;87(5):377-385.
  Viechtbauer W. Bias and efficiency of meta-analytic variance estimators
  in the random-effects model. J Educ Behav Stat. 2005;30(3):261-293.
"""

from __future__ import annotations

from .model import DataError

#: Absolute and relative tolerance for the iterative estimators.
_TOL = 1e-13
_MAX_ITER = 10_000


def _weighted_mean(y: list[float], w: list[float]) -> float:
    return sum(wi * yi for wi, yi in zip(w, y)) / sum(w)


def tau2_dl(y: list[float], v: list[float]) -> float:
    """DerSimonian-Laird method-of-moments estimate, truncated at zero."""
    k = len(y)
    if k < 2:
        return 0.0
    w = [1.0 / vi for vi in v]
    sum_w = sum(w)
    mu = _weighted_mean(y, w)
    q = sum(wi * (yi - mu) ** 2 for wi, yi in zip(w, y))
    c = sum_w - sum(wi * wi for wi in w) / sum_w
    return max(0.0, (q - (k - 1)) / c) if c > 0 else 0.0


def _likelihood_tau2(y: list[float], v: list[float], restricted: bool) -> float:
    """REML or ML estimate by fixed-point iteration on the score equation.

    Setting the derivative of the log-likelihood to zero gives

        tau2 = sum w^2 ((y - mu)^2 - v) / sum w^2     (+ 1 / sum w for REML)

    with w = 1 / (v + tau2) and mu the weighted mean. Iterating that from the
    DerSimonian-Laird estimate is Fisher scoring for this model. The result is
    truncated at zero, the boundary of the parameter space.
    """
    if len(y) < 2:
        return 0.0
    tau2 = tau2_dl(y, v)
    for _ in range(_MAX_ITER):
        w = [1.0 / (vi + tau2) for vi in v]
        sum_w = sum(w)
        mu = _weighted_mean(y, w)
        sum_w2 = sum(wi * wi for wi in w)
        update = sum(wi * wi * ((yi - mu) ** 2 - vi) for wi, yi, vi in zip(w, y, v)) / sum_w2
        if restricted:
            update += 1.0 / sum_w
        update = max(0.0, update)
        if abs(update - tau2) <= _TOL * max(1.0, tau2):
            return update
        tau2 = update
    label = "REML" if restricted else "ML"
    raise DataError(
        f"the {label} estimate of tau-squared did not converge; try "
        f"tau2_method 'PM' or 'DL'"
    )


def tau2_reml(y: list[float], v: list[float]) -> float:
    """Restricted maximum likelihood estimate."""
    return _likelihood_tau2(y, v, restricted=True)


def tau2_ml(y: list[float], v: list[float]) -> float:
    """Maximum likelihood estimate."""
    return _likelihood_tau2(y, v, restricted=False)


def tau2_pm(y: list[float], v: list[float]) -> float:
    """Paule-Mandel estimate: the tau2 at which generalised Q equals k - 1.

    Generalised Q, sum w (y - mu)^2 with w = 1 / (v + tau2), falls
    monotonically as tau2 grows, so the root is bracketed and found by
    bisection to full double precision. If Q is already at most k - 1 when
    tau2 is zero, the estimate is zero.
    """
    k = len(y)
    if k < 2:
        return 0.0

    def excess(tau2: float) -> float:
        w = [1.0 / (vi + tau2) for vi in v]
        mu = _weighted_mean(y, w)
        return sum(wi * (yi - mu) ** 2 for wi, yi in zip(w, y)) - (k - 1)

    if excess(0.0) <= 0:
        return 0.0
    low, high = 0.0, max(tau2_dl(y, v), 1e-8)
    for _ in range(2000):
        if excess(high) < 0:
            break
        low, high = high, high * 2
    for _ in range(400):
        mid = (low + high) / 2
        if excess(mid) > 0:
            low = mid
        else:
            high = mid
        if high - low <= 1e-16 * max(1.0, high):
            break
    return (low + high) / 2


_ESTIMATORS = {
    "DL": tau2_dl,
    "REML": tau2_reml,
    "ML": tau2_ml,
    "PM": tau2_pm,
}


def estimate_tau2(y: list[float], v: list[float], method: str) -> float:
    """tau-squared by the named method: DL, REML, ML or PM."""
    try:
        estimator = _ESTIMATORS[method]
    except KeyError:
        raise DataError(
            f"unknown tau2_method {method!r}; use one of "
            f"{', '.join(_ESTIMATORS)}"
        ) from None
    return estimator(y, v)
