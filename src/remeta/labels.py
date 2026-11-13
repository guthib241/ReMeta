"""Words and number formats shared by the text report and the HTML report.

The two must never disagree about what a verdict is called or how a number
is printed, so both take them from here.
"""

from __future__ import annotations

from .impact import Severity
from .model import MetaAnalysis

LABEL = {
    Severity.REVERSED: "DIRECTION REVERSED",
    Severity.UNPOOLABLE: "CANNOT BE POOLED",
    Severity.SIGNIFICANCE: "SIGNIFICANCE CHANGED",
    Severity.SUBSTANTIAL: "SUBSTANTIAL SHIFT",
    Severity.MINIMAL: "MINIMAL SHIFT",
    Severity.NO_RETRACTIONS: "NO RETRACTIONS",
    Severity.UNVERIFIED: "UNVERIFIED",
}

ACTION = {
    Severity.REVERSED: "human review recommended",
    Severity.UNPOOLABLE: "human review recommended",
    Severity.SIGNIFICANCE: "human review recommended",
    Severity.SUBSTANTIAL: "no review required, but the estimate moved",
    Severity.MINIMAL: "no review required",
    Severity.NO_RETRACTIONS: "no review required",
    Severity.UNVERIFIED: "check the input against the published forest plot",
}

MODEL_LABEL = {"random": "random-effects", "fixed": "fixed-effect"}

TAU2_LABEL = {
    "DL": "DerSimonian-Laird",
    "REML": "REML",
    "ML": "maximum likelihood",
    "PM": "Paule-Mandel",
}

CI_LABEL = {"wald": "Wald CI", "hksj": "Hartung-Knapp CI"}

SMD_LABEL = {
    "revman5": "Hedges' g, RevMan 5",
    "metafor": "Hedges' g, exact correction",
    "cohen": "Cohen's d",
}


def describe_model(ma: MetaAnalysis) -> str:
    """The model and every method choice behind it, in one line."""
    if ma.pooling == "Peto":
        detail = f"Peto, {CI_LABEL[ma.ci_method]}"
    elif ma.pooling == "MH" and ma.model == "fixed":
        detail = f"Mantel-Haenszel, {CI_LABEL[ma.ci_method]}"
    elif ma.pooling == "MH":
        detail = f"Mantel-Haenszel, {TAU2_LABEL[ma.tau2_method]}, {CI_LABEL[ma.ci_method]}"
    elif ma.model == "fixed":
        detail = f"inverse variance, {CI_LABEL[ma.ci_method]}"
    else:
        detail = f"{TAU2_LABEL[ma.tau2_method]}, {CI_LABEL[ma.ci_method]}"
    if ma.uses_means:
        detail += f", {SMD_LABEL[ma.smd_method]}"
    if ma.include_double_zero:
        detail += ", double zeros pooled"
    return f"{MODEL_LABEL[ma.model]} ({detail})"

#: Printed whenever an analysis declares simulated_removal. There is no flag
#: to suppress it and there must never be one: without it a reader sees real
#: trials under "removed" and concludes they were retracted.
SIMULATED_BANNER = (
    "SIMULATED REMOVAL — the studies removed below are NOT retracted. "
    "This is a hypothetical recalculation, not a retraction impact."
)


def fmt_value(x: float) -> str:
    """Format an effect estimate the way a forest plot would print it."""
    magnitude = abs(x)
    if magnitude >= 0.1 or magnitude == 0:
        return f"{x:.2f}"
    if magnitude >= 0.01:
        return f"{x:.3f}"
    return f"{x:.4f}"


def fmt_range(low: float, high: float) -> str:
    """An interval as a forest plot prints it: 0.56–0.96, or -0.62 to -0.12.

    A dash between negative numbers reads as a minus sign, so a range with a
    negative bound is written with "to".
    """
    if low < 0 or high < 0:
        return f"{fmt_value(low)} to {fmt_value(high)}"
    return f"{fmt_value(low)}–{fmt_value(high)}"


def fmt_p(p: float) -> str:
    if p < 0.001:
        return "<0.001"
    return f"{p:.3f}"


def fmt_pct(x: float) -> str:
    return f"{x:+.1f}%"
