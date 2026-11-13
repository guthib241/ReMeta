"""Probability distributions, standard library only.

Normal, chi-square and Student-t tails and quantiles, implemented directly so
ReMeta never needs scipy. Student-t comes from the regularised incomplete
beta function, evaluated by Lentz's continued fraction; chi-square from the
regularised incomplete gamma function.

Every function here is tested against scipy's values, frozen in
tests/fixtures/reference_values.json.

Reference:
  Press WH, Teukolsky SA, Vetterling WT, Flannery BP. Numerical Recipes,
  3rd edition, sections 6.2 and 6.4. Cambridge University Press; 2007.
"""

from __future__ import annotations

import math

_TINY = 1e-300
_EPS = 1e-16
_MAX_ITER = 10_000


# --------------------------------------------------------------------------
# normal
# --------------------------------------------------------------------------

def norm_sf(x: float) -> float:
    """Upper tail of the standard normal distribution, P(Z > x)."""
    return 0.5 * math.erfc(x / math.sqrt(2.0))


def norm_quantile(confidence: float) -> float:
    """Two-sided critical value: c with P(|Z| <= c) = confidence."""
    if not 0 < confidence < 1:
        raise ValueError("confidence must be in (0, 1)")
    target = (1 - confidence) / 2
    low, high = 0.0, 40.0
    for _ in range(200):
        mid = (low + high) / 2
        if norm_sf(mid) > target:
            low = mid
        else:
            high = mid
    return (low + high) / 2


# --------------------------------------------------------------------------
# chi-square
# --------------------------------------------------------------------------

def chi2_sf(q: float, df: float) -> float:
    """Upper tail of the chi-square distribution, P(X > q).

    Regularised upper incomplete gamma Q(df/2, q/2): a series for the lower
    tail when q is small relative to df, Lentz's continued fraction for the
    upper tail otherwise.
    """
    if df <= 0:
        return 1.0
    x, a = q / 2.0, df / 2.0
    if x <= 0:
        return 1.0
    log_prefactor = -x + a * math.log(x) - math.lgamma(a)
    if x < a + 1:
        total = term = 1.0 / a
        n = 0
        while n < _MAX_ITER:
            n += 1
            term *= x / (a + n)
            total += term
            if abs(term) < abs(total) * _EPS:
                break
        return max(0.0, min(1.0, 1.0 - total * math.exp(log_prefactor)))
    b, c, d = x + 1 - a, 1 / _TINY, 1 / (x + 1 - a)
    h = d
    for i in range(1, _MAX_ITER):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        if abs(d) < _TINY:
            d = _TINY
        c = b + an / c
        if abs(c) < _TINY:
            c = _TINY
        d = 1 / d
        delta = d * c
        h *= delta
        if abs(delta - 1) < _EPS:
            break
    return max(0.0, min(1.0, h * math.exp(log_prefactor)))


# --------------------------------------------------------------------------
# Student t
# --------------------------------------------------------------------------

def _beta_continued_fraction(a: float, b: float, x: float) -> float:
    """Continued fraction for the incomplete beta function (Lentz's method)."""
    qab, qap, qam = a + b, a + 1, a - 1
    c = 1.0
    d = 1 - qab * x / qap
    if abs(d) < _TINY:
        d = _TINY
    d = 1 / d
    h = d
    for m in range(1, _MAX_ITER + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1 + aa * d
        if abs(d) < _TINY:
            d = _TINY
        c = 1 + aa / c
        if abs(c) < _TINY:
            c = _TINY
        d = 1 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1 + aa * d
        if abs(d) < _TINY:
            d = _TINY
        c = 1 + aa / c
        if abs(c) < _TINY:
            c = _TINY
        d = 1 / d
        delta = d * c
        h *= delta
        if abs(delta - 1) < _EPS:
            break
    return h


def betainc(a: float, b: float, x: float) -> float:
    """Regularised incomplete beta function I_x(a, b)."""
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    log_front = (
        math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
        + a * math.log(x) + b * math.log1p(-x)
    )
    front = math.exp(log_front)
    # The continued fraction converges fast on one side of the mode; use the
    # symmetry I_x(a, b) = 1 - I_{1-x}(b, a) on the other.
    if x < (a + 1) / (a + b + 2):
        return front * _beta_continued_fraction(a, b, x) / a
    return 1.0 - front * _beta_continued_fraction(b, a, 1 - x) / b


def _check_df(df: float) -> None:
    if not df > 0:
        raise ValueError(f"degrees of freedom must be positive, got {df}")


def t_sf(x: float, df: float) -> float:
    """Upper tail of Student's t distribution, P(T > x)."""
    _check_df(df)
    if x < 0:
        return 1.0 - t_sf(-x, df)
    return 0.5 * betainc(df / 2, 0.5, df / (df + x * x))


def t_cdf(x: float, df: float) -> float:
    """Cumulative distribution of Student's t, P(T <= x)."""
    return 1.0 - t_sf(x, df)


def t_quantile(confidence: float, df: float) -> float:
    """Two-sided critical value: c with P(|T| <= c) = confidence."""
    if not 0 < confidence < 1:
        raise ValueError("confidence must be in (0, 1)")
    _check_df(df)
    target = (1 - confidence) / 2
    high = 1.0
    while t_sf(high, df) > target:
        high *= 2
    low = 0.0
    for _ in range(200):
        mid = (low + high) / 2
        if t_sf(mid, df) > target:
            low = mid
        else:
            high = mid
    return (low + high) / 2
