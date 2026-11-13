"""A self-contained HTML report: the gate, the verdict and a forest plot.

`remeta check FILE --html report.html` writes one file that opens anywhere
without a network connection: inline styles, a few lines of inline script
for the tooltip, and an SVG forest plot per analysis. Retracted studies are
marked in words as well as colour, and every number in a plot is also in a
table beneath it, so nothing depends on seeing colour or hovering.

Standard library only, like the rest of ReMeta. Every piece of text that
came from an input file is escaped.
"""

from __future__ import annotations

import html
import math
from dataclasses import dataclass

from . import __version__
from .impact import GateState, Impact, Severity
from .labels import (
    ACTION,
    LABEL,
    SIMULATED_BANNER,
    describe_model,
    fmt_p,
    fmt_pct,
    fmt_range,
    fmt_value,
)
from .model import RATIO_MEASURES, DataError, MetaAnalysis, Study
from .stats import Z_95, PooledResult, effect_size


def esc(value: object) -> str:
    """Escape text for HTML content and attribute values alike."""
    return html.escape(str(value), quote=True)


# --------------------------------------------------------------------------
# axis
# --------------------------------------------------------------------------

_RATIO_STEPS = (1.25, 2.0, 2.5, 4.0, 5.0, 10.0)


@dataclass(frozen=True)
class AxisScale:
    """A horizontal axis centred on the null: log for ratios, linear otherwise.

    Centring on the null is the forest-plot convention (RevMan draws its axes
    this way): neither direction of effect is given more room than the other.
    """

    low: float
    high: float
    log: bool
    width: float
    ticks: tuple[float, ...]

    def _t(self, value: float) -> float:
        return math.log10(value) if self.log else value

    def x(self, value: float) -> float:
        low, high = self._t(self.low), self._t(self.high)
        return (self._t(value) - low) / (high - low) * self.width

    def clamp(self, value: float) -> tuple[float, bool]:
        """`value` pulled inside the axis, and whether it had to be."""
        if self.log and value <= 0:
            return self.low, True
        if value < self.low:
            return self.low, True
        if value > self.high:
            return self.high, True
        return value, False

    @classmethod
    def for_values(
        cls,
        values: list[float],
        log: bool,
        width: float,
        extent: list[float] | None = None,
    ) -> "AxisScale":
        """An axis showing every one of `values`, and `extent` where it can.

        `values` must be visible: study estimates and pooled intervals.
        `extent` (study interval bounds) widens the axis by at most a decade
        on a log scale, or threefold on a linear one; beyond that an
        interval is clipped and drawn with an arrow.
        """

        def distance(v: float) -> float | None:
            if not math.isfinite(v) or (log and v <= 0):
                return None
            return abs(math.log10(v)) if log else abs(v)

        core = max([d for d in map(distance, values) if d is not None] + [0.0])
        if core == 0:
            core = 0.1 if log else 1.0
        core *= 1.08
        wide = max([d for d in map(distance, extent or []) if d is not None] + [0.0]) * 1.08
        cap = core + 1.0 if log else core * 3.0
        half = max(core, min(wide, cap))
        if log:
            return cls(10.0 ** -half, 10.0 ** half, True, width, tuple(_log_ticks(half)))
        return cls(-half, half, False, width, tuple(_linear_ticks(half)))


def _round_inward(bound: float) -> float:
    """`bound` cut to two significant figures, towards the null of 1."""
    k = math.floor(math.log10(bound))
    return math.floor(bound / 10 ** (k - 1)) / 10 ** -(k - 1) if k >= 1 else \
        math.floor(bound * 10 ** (1 - k)) / 10 ** (1 - k)


def _log_ticks(half: float) -> list[float]:
    if half >= 1:
        step = max(1, math.ceil(2 * half / 6))
        n = int(half // step)
        return [10.0 ** (i * step) for i in range(-n, n + 1)]
    ticks = {1.0}
    # The outermost tick is the largest step inside the axis; the inner one
    # is the step nearest halfway out, if it differs.
    inside = [m for m in _RATIO_STEPS if math.log10(m) <= half + 1e-12]
    if inside:
        outer = inside[-1]
        ticks.update({outer, 1.0 / outer})
        inner = min(inside, key=lambda m: abs(math.log10(m) - half / 2))
        if inner < outer:
            ticks.update({inner, 1.0 / inner})
    if len(ticks) < 3:
        edge = _round_inward(10 ** half)
        if edge > 1:
            ticks.update({edge, 1.0 / edge})
    return sorted(ticks)


def _linear_ticks(half: float) -> list[float]:
    raw = 2 * half / 4
    k = math.floor(math.log10(raw))
    mantissa = raw / 10 ** k
    step = min((1.0, 2.0, 2.5, 5.0, 10.0), key=lambda c: abs(c - mantissa)) * 10 ** k
    n = int(half // step + 1e-9)
    return [i * step for i in range(-n, n + 1)]


def _tick_label(value: float) -> str:
    return "0" if value == 0 else f"{value:.3g}"


# --------------------------------------------------------------------------
# per-study numbers
# --------------------------------------------------------------------------

@dataclass(frozen=True)
class StudyRow:
    study: Study
    estimate: float | None      # on the reporting scale
    low: float | None
    high: float | None
    weight: float | None        # percent, as analysed
    weight_after: float | None  # percent, without retracted studies
    excluded: str | None        # why it was left out, if it was


def _peto_effect(study: Study) -> tuple[float, float] | None:
    a, n1 = float(study.events_treat), float(study.total_treat)  # type: ignore[arg-type]
    c, n2 = float(study.events_control), float(study.total_control)  # type: ignore[arg-type]
    n = n1 + n2
    events, others = a + c, n - a - c
    if events == 0 or others == 0:
        return None
    o_minus_e = a - n1 * events / n
    v = n1 * n2 * events * others / (n * n * (n - 1))
    return o_minus_e / v, 1.0 / v


def study_rows(ma: MetaAnalysis, impact: Impact) -> list[StudyRow]:
    """Each study's own estimate and 95% interval, as the analysis computes it."""
    ratio = ma.measure in RATIO_MEASURES
    original = impact.original
    after = impact.recalculated
    excluded: dict[str, str] = {}
    for result in (original, after):
        if result is not None:
            excluded.update(result.excluded)
    rows = []
    for study in ma.studies:
        effect: tuple[float, float] | None
        try:
            if ma.pooling == "Peto" and study.has_table:
                effect = _peto_effect(study)
            else:
                effect = effect_size(study, ma.measure,
                                     include_double_zero=ma.include_double_zero,
                                     smd_method=ma.smd_method)
        except DataError:
            effect = None
        estimate = low = high = None
        if effect is not None:
            y, v = effect
            se = math.sqrt(v)
            transform = math.exp if ratio else (lambda t: t)
            estimate, low, high = transform(y), transform(y - Z_95 * se), transform(y + Z_95 * se)
        rows.append(StudyRow(
            study=study,
            estimate=estimate,
            low=low,
            high=high,
            weight=None if original is None else original.weights.get(study.id),
            weight_after=None if after is None else after.weights.get(study.id),
            excluded=excluded.get(study.id) if effect is None or study.id in excluded else None,
        ))
    return rows


# --------------------------------------------------------------------------
# icons and badges
# --------------------------------------------------------------------------

STATUS_OF_SEVERITY = {
    Severity.REVERSED: "critical",
    Severity.UNPOOLABLE: "critical",
    Severity.SIGNIFICANCE: "serious",
    Severity.UNVERIFIED: "warning",
    Severity.SUBSTANTIAL: "warning",
    Severity.MINIMAL: "good",
    Severity.NO_RETRACTIONS: "good",
}

STATUS_OF_GATE = {
    GateState.REPRODUCED: "good",
    GateState.PARTIAL: "good",
    GateState.FAILED: "critical",
    GateState.UNANCHORED: "warning",
}

_ICON_GLYPH = {
    # A check, an exclamation mark, a cross: shape carries the meaning too.
    "good": '<path d="M4.2 8.3l2.4 2.4 5-5.2" fill="none" stroke="var(--on-status)" '
            'stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"/>',
    "warning": '<path d="M8 4.2v4.6" stroke="var(--on-warning)" stroke-width="1.8" '
               'stroke-linecap="round"/><circle cx="8" cy="11.4" r="1.05" fill="var(--on-warning)"/>',
    "serious": '<path d="M8 4.2v4.6" stroke="var(--on-status)" stroke-width="1.8" '
               'stroke-linecap="round"/><circle cx="8" cy="11.4" r="1.05" fill="var(--on-status)"/>',
    "critical": '<path d="M5.4 5.4l5.2 5.2M10.6 5.4l-5.2 5.2" stroke="var(--on-status)" '
                'stroke-width="1.8" stroke-linecap="round"/>',
}


def icon(status: str) -> str:
    return (f'<svg class="icon" viewBox="0 0 16 16" width="16" height="16" aria-hidden="true">'
            f'<circle cx="8" cy="8" r="7.5" fill="var(--status-{status})"/>'
            f'{_ICON_GLYPH[status]}</svg>')


def badge(status: str, text: str) -> str:
    return f'<span class="badge">{icon(status)}<span>{esc(text)}</span></span>'


# --------------------------------------------------------------------------
# forest plot
# --------------------------------------------------------------------------

W = 760
PLOT_X0 = 238
PLOT_W = 300
EST_X = 556
ROW_H = 26
HEADER_H = 30
NAME_CHARS = 30


def _truncate(text: str, limit: int) -> str:
    return text if len(text) <= limit else text[: limit - 1] + "…"


def _diamond(scale: AxisScale, result: PooledResult, yc: float, cls: str) -> str:
    lo, _ = scale.clamp(result.ci_low)
    hi, _ = scale.clamp(result.ci_high)
    mid, _ = scale.clamp(result.estimate)
    x_lo, x_mid, x_hi = (PLOT_X0 + scale.x(v) for v in (lo, mid, hi))
    return (f'<polygon class="{cls}" points="{x_lo:.1f},{yc:.1f} {x_mid:.1f},{yc - 7:.1f} '
            f'{x_hi:.1f},{yc:.1f} {x_mid:.1f},{yc + 7:.1f}"/>')


def _published_diamond(scale: AxisScale, ma: MetaAnalysis, yc: float) -> str:
    assert ma.reported_estimate is not None
    est = ma.reported_estimate
    lo = ma.reported_ci_low if ma.reported_ci_low is not None else est
    hi = ma.reported_ci_high if ma.reported_ci_high is not None else est
    fake = PooledResult(est, lo, hi, 0.0, 0.0, 1.0, 0, 0.0, 0.0, 0, 1.0, 0.0, "", {})
    return _diamond(scale, fake, yc, "diamond published")


def forest_plot(ma: MetaAnalysis, impact: Impact) -> str:
    rows = study_rows(ma, impact)
    original, after = impact.original, impact.recalculated
    gate_failed = impact.severity is Severity.UNVERIFIED
    ratio = ma.measure in RATIO_MEASURES

    pooled: list[tuple[str, str, PooledResult | None]] = []
    if original is not None:
        pooled.append(("Computed from these studies" if gate_failed else "All studies, as analysed",
                       "diamond original", original))
    if gate_failed and ma.reported_estimate is not None:
        pooled.append(("As published", "published", None))
    elif after is not None:
        pooled.append(("Without retracted studies", "diamond after", after))

    core = [r.estimate for r in rows if r.estimate is not None]
    for _, _, result in pooled:
        if result is not None:
            core += [result.ci_low, result.ci_high, result.estimate]
    if gate_failed and ma.reported_estimate is not None:
        core += [v for v in (ma.reported_estimate, ma.reported_ci_low, ma.reported_ci_high)
                 if v is not None]
    extent = [v for r in rows for v in (r.low, r.high) if v is not None]
    scale = AxisScale.for_values(core, log=ratio, width=PLOT_W, extent=extent)
    null_x = PLOT_X0 + scale.x(1.0 if ratio else 0.0)

    weights = [r.weight for r in rows if r.weight]
    max_weight = max(weights) if weights else 1.0

    body: list[str] = []
    y = HEADER_H
    rows_top = y
    for row in rows:
        yc = y + ROW_H / 2
        study = row.study
        status = "retracted" if study.retracted else "retained"
        if row.excluded:
            status = "excluded"
        number = (f"{fmt_value(row.estimate)} ({fmt_range(row.low, row.high)})"
                  if row.estimate is not None and row.low is not None and row.high is not None
                  else "—")
        weight = f"{row.weight:.1f}%" if row.weight is not None else "—"
        label = f"{study.id}, {status}"
        if row.excluded:
            label += f": {row.excluded}"
        else:
            label += f", {ma.measure} {number}, weight {weight}"
        name_limit = NAME_CHARS - (12 if status != "retained" else 0)
        tag = f'<tspan class="tag"> · {status}</tspan>' if status != "retained" else ""
        parts = [
            f'<g class="study-row {status}" tabindex="0" role="img" aria-label="{esc(label)}" '
            f'data-value="{esc(f"{ma.measure} {number}")}" '
            f'data-label="{esc(f"{study.id} · {status} · weight {weight}")}">',
            f'<rect class="hit" x="0" y="{y:.1f}" width="{W}" height="{ROW_H}"/>',
            f'<text class="name" x="4" y="{yc + 4:.1f}">{esc(_truncate(study.id, name_limit))}{tag}</text>',
        ]
        if row.excluded or row.estimate is None:
            reason = row.excluded or "no estimate"
            parts.append(f'<text class="excluded-note" x="{PLOT_X0 + 4}" y="{yc + 4:.1f}">'
                         f'{esc(_truncate(reason, 46))}</text>')
        else:
            assert row.low is not None and row.high is not None
            lo, clip_lo = scale.clamp(row.low)
            hi, clip_hi = scale.clamp(row.high)
            x_lo, x_hi = PLOT_X0 + scale.x(lo), PLOT_X0 + scale.x(hi)
            mark = "mark-retracted" if study.retracted else "mark-retained"
            parts.append(f'<line class="ci {mark}" x1="{x_lo:.1f}" y1="{yc:.1f}" '
                         f'x2="{x_hi:.1f}" y2="{yc:.1f}"/>')
            if clip_lo:
                parts.append(f'<polygon class="clip-arrow {mark}" points="{x_lo:.1f},{yc:.1f} '
                             f'{x_lo + 6:.1f},{yc - 4:.1f} {x_lo + 6:.1f},{yc + 4:.1f}"/>')
            if clip_hi:
                parts.append(f'<polygon class="clip-arrow {mark}" points="{x_hi:.1f},{yc:.1f} '
                             f'{x_hi - 6:.1f},{yc - 4:.1f} {x_hi - 6:.1f},{yc + 4:.1f}"/>')
            est, _ = scale.clamp(row.estimate)
            side = 8 + 10 * math.sqrt((row.weight or 0) / max_weight) if max_weight else 8
            x_est = PLOT_X0 + scale.x(est)
            parts.append(f'<rect class="square {mark}" x="{x_est - side / 2:.1f}" '
                         f'y="{yc - side / 2:.1f}" width="{side:.1f}" height="{side:.1f}"/>')
        parts.append(f'<text class="num" x="{EST_X}" y="{yc + 4:.1f}">{esc(number)}</text>')
        parts.append(f'<text class="num" x="{W - 4}" y="{yc + 4:.1f}" text-anchor="end">'
                     f'{esc(weight)}</text>')
        parts.append("</g>")
        body.append("".join(parts))
        y += ROW_H

    y += 8
    body.append(f'<line class="rule" x1="0" y1="{y:.1f}" x2="{W}" y2="{y:.1f}"/>')
    y += 6
    for title, cls, result in pooled:
        yc = y + ROW_H / 2
        if result is None:
            number = (_published_text(ma))
            shape = _published_diamond(scale, ma, yc)
            value = f"{ma.measure} {number}"
            weight = ""
        else:
            number = f"{fmt_value(result.estimate)} ({fmt_range(result.ci_low, result.ci_high)})"
            shape = _diamond(scale, result, yc, cls)
            value = f"{ma.measure} {number}"
            weight = "100%"
        body.append(
            f'<g class="pooled-row" tabindex="0" role="img" '
            f'aria-label="{esc(f"{title}, {value}")}" data-value="{esc(value)}" '
            f'data-label="{esc(title)}">'
            f'<rect class="hit" x="0" y="{y:.1f}" width="{W}" height="{ROW_H}"/>'
            f'<text class="name pooled-name" x="4" y="{yc + 4:.1f}">{esc(title)}</text>'
            f'{shape}'
            f'<text class="num strong" x="{EST_X}" y="{yc + 4:.1f}">{esc(number)}</text>'
            f'<text class="num" x="{W - 4}" y="{yc + 4:.1f}" text-anchor="end">{weight}</text>'
            f'</g>'
        )
        y += ROW_H
    rows_bottom = y

    axis_y = rows_bottom + 6
    axis: list[str] = []
    for tick in scale.ticks:
        x = PLOT_X0 + scale.x(tick)
        axis.append(f'<line class="grid" x1="{x:.1f}" y1="{rows_top - 4}" x2="{x:.1f}" '
                    f'y2="{axis_y:.1f}"/>')
        axis.append(f'<line class="axis" x1="{x:.1f}" y1="{axis_y:.1f}" x2="{x:.1f}" '
                    f'y2="{axis_y + 4:.1f}"/>')
        axis.append(f'<text class="tick" x="{x:.1f}" y="{axis_y + 17:.1f}" '
                    f'text-anchor="middle">{esc(_tick_label(tick))}</text>')
    axis.append(f'<line class="axis" x1="{PLOT_X0}" y1="{axis_y:.1f}" x2="{PLOT_X0 + PLOT_W}" '
                f'y2="{axis_y:.1f}"/>')
    axis.append(f'<line class="null" x1="{null_x:.1f}" y1="{rows_top - 4}" x2="{null_x:.1f}" '
                f'y2="{axis_y:.1f}"/>')
    axis_title = f"{ma.measure}, log scale" if ratio else ma.measure
    axis.append(f'<text class="tick" x="{PLOT_X0 + PLOT_W / 2:.1f}" y="{axis_y + 34:.1f}" '
                f'text-anchor="middle">{esc(axis_title)}</text>')
    height = axis_y + 42

    header = (
        f'<text class="head" x="4" y="18">Study</text>'
        f'<text class="head" x="{EST_X}" y="18">{esc(ma.measure)} (95% CI)</text>'
        f'<text class="head" x="{W - 4}" y="18" text-anchor="end">Weight</text>'
    )
    description = (f"Forest plot of {len(rows)} studies for {ma.id}, with the pooled "
                   f"{ma.measure} before and after removing retracted studies.")
    return (
        f'<svg class="forest" viewBox="0 0 {W} {height:.0f}" role="group" '
        f'aria-label="{esc(description)}">'
        f'{header}{"".join(axis)}{"".join(body)}</svg>'
    )


def _published_text(ma: MetaAnalysis) -> str:
    assert ma.reported_estimate is not None
    text = fmt_value(ma.reported_estimate)
    if ma.reported_ci_low is not None and ma.reported_ci_high is not None:
        text += f" ({fmt_range(ma.reported_ci_low, ma.reported_ci_high)})"
    return text


def legend(ma: MetaAnalysis, impact: Impact) -> str:
    """Name every kind of mark the plot draws, and no others."""
    gate_failed = impact.severity is Severity.UNVERIFIED
    items = []
    if any(not s.retracted for s in ma.studies):
        items.append(('<rect x="3" y="3" width="10" height="10" class="mark-retained"/>',
                      "Retained study"))
    if ma.retracted_studies:
        items.append(('<rect x="3" y="3" width="10" height="10" class="mark-retracted"/>',
                      "Retracted study"))
    items.append(('<polygon points="1,8 8,3 15,8 8,13" class="diamond original"/>',
                  "Pooled, as computed" if gate_failed else "Pooled, as analysed"))
    if gate_failed:
        items.append(('<polygon points="1,8 8,3 15,8 8,13" class="diamond published"/>',
                      "Pooled, as published"))
    elif impact.recalculated is not None:
        items.append(('<polygon points="1,8 8,3 15,8 8,13" class="diamond after"/>',
                      "Pooled, without retracted studies"))
    return '<ul class="legend">' + "".join(
        f'<li><svg viewBox="0 0 16 16" width="16" height="16" aria-hidden="true">{shape}</svg>'
        f'{esc(text)}</li>'
        for shape, text in items
    ) + "</ul>"


# --------------------------------------------------------------------------
# page
# --------------------------------------------------------------------------

def _tile(label: str, value: str, detail: str = "") -> str:
    extra = f'<div class="tile-detail">{esc(detail)}</div>' if detail else ""
    return (f'<div class="tile"><div class="tile-label">{esc(label)}</div>'
            f'<div class="tile-value">{esc(value)}</div>{extra}</div>')


def _result_text(measure: str, result: PooledResult) -> tuple[str, str]:
    value = f"{measure} {fmt_value(result.estimate)} ({fmt_range(result.ci_low, result.ci_high)})"
    detail = f"p {fmt_p(result.p_value)} · {result.k} studies · I² {result.i_squared:.0f}%"
    return value, detail


def _gate_section(impact: Impact) -> str:
    gate = impact.gate
    out = [f'<div class="gate">{badge(STATUS_OF_GATE[gate.state], "GATE: " + gate.state.value.upper())}'
           f'<p>{esc(gate.describe())}</p>']
    if gate.comparisons:
        out.append('<div class="scroll"><table class="compare"><thead><tr><th>Value</th>'
                   '<th>Published</th><th>Computed</th><th>Difference</th><th>Tolerance</th>'
                   '<th>Within</th></tr></thead><tbody>')
        for c in gate.comparisons:
            out.append(
                f'<tr><td>{esc(c.name)}</td><td>{c.reported:.4f}</td><td>{c.computed:.4f}</td>'
                f'<td>{c.difference:+.5f}</td><td>{c.tolerance:g}</td>'
                f'<td>{"yes" if c.within else "no"}</td></tr>'
            )
        out.append("</tbody></table></div>")
    out.append("</div>")
    return "".join(out)


def _data_table(ma: MetaAnalysis, impact: Impact) -> str:
    rows = study_rows(ma, impact)
    out = [
        '<details class="data-view"><summary>Every number in the plot</summary>'
        '<div class="scroll"><table class="data">'
        f'<thead><tr><th>Study</th><th>Status</th><th>{esc(ma.measure)} (95% CI)</th>'
        '<th>Weight, as analysed</th><th>Weight, without retracted</th></tr></thead><tbody>'
    ]
    for row in rows:
        status = "excluded" if row.excluded else ("retracted" if row.study.retracted else "retained")
        number = (f"{fmt_value(row.estimate)} ({fmt_range(row.low, row.high)})"
                  if row.estimate is not None and row.low is not None and row.high is not None
                  else esc(row.excluded or "—"))
        out.append(
            f'<tr><td>{esc(row.study.id)}</td><td>{status}</td><td>{esc(number)}</td>'
            f'<td>{"—" if row.weight is None else f"{row.weight:.1f}%"}</td>'
            f'<td>{"—" if row.weight_after is None else f"{row.weight_after:.1f}%"}</td></tr>'
        )
    for title, result in (("All studies, as analysed", impact.original),
                          ("Without retracted studies", impact.recalculated)):
        if result is None:
            continue
        out.append(
            f'<tr class="pooled"><td>{esc(title)}</td><td>pooled</td>'
            f'<td>{esc(fmt_value(result.estimate))} ({esc(fmt_range(result.ci_low, result.ci_high))})</td>'
            f'<td colspan="2">p {esc(fmt_p(result.p_value))}, I² {result.i_squared:.0f}%, '
            f'τ² {result.tau_squared:.3f}</td></tr>'
        )
    out.append("</tbody></table></div></details>")
    return "".join(out)


def _analysis_section(index: int, ma: MetaAnalysis, impact: Impact) -> str:
    severity = impact.severity
    out = [f'<section class="analysis" id="analysis-{index}">']
    if ma.simulated_removal:
        out.append(f'<p class="banner">{esc(SIMULATED_BANNER)}</p>')
    out.append(f'<h2>{esc(ma.title or ma.id)}</h2>')
    meta = [f"Analysis {ma.id}", f"Measure {ma.measure}", describe_model(ma)]
    if ma.outcome:
        meta.insert(1, f"Outcome {ma.outcome}")
    out.append(f'<p class="meta">{" · ".join(esc(m) for m in meta)}</p>')
    out.append(_gate_section(impact))

    out.append(f'<div class="verdict">{badge(STATUS_OF_SEVERITY[severity], LABEL[severity])}'
               f'<span class="action">{esc(ACTION[severity])}</span></div>')
    if severity is Severity.UNVERIFIED:
        out.append('<p class="no-verdict"><strong>No verdict is issued.</strong> ReMeta could '
                   'not reproduce the published result from these studies, so removing the '
                   'retracted ones would say nothing reliable about the review.</p>')

    tiles = []
    if impact.original is not None:
        value, detail = _result_text(ma.measure, impact.original)
        tiles.append(_tile("Computed from these studies" if severity is Severity.UNVERIFIED
                           else "As analysed", value, detail))
    if impact.recalculated is not None:
        value, detail = _result_text(ma.measure, impact.recalculated)
        tiles.append(_tile("Without retracted studies", value, detail))
    if impact.evolution_pct is not None:
        tiles.append(_tile("Change in estimate", fmt_pct(impact.evolution_pct)))
    if impact.removed:
        tiles.append(_tile("Retracted weight", f"{impact.retracted_weight_pct:.1f}%",
                           ", ".join(impact.removed)))
    if tiles:
        out.append('<div class="tiles">' + "".join(tiles) + "</div>")

    if impact.removed and impact.vitality is not None:
        met = impact.vitality.criteria_met()
        out.append(f'<p class="vitality">VITALITY Study I criteria: '
                   f'{esc(", ".join(met) if met else "none met")}</p>')

    out.append('<figure class="plot">' + legend(ma, impact) + forest_plot(ma, impact) +
               '</figure>')
    out.append(_data_table(ma, impact))
    if impact.notes:
        out.append('<ul class="notes">' + "".join(f"<li>{esc(n)}</li>" for n in impact.notes)
                   + "</ul>")
    out.append("</section>")
    return "".join(out)


def _summary(pairs: list[tuple[MetaAnalysis, Impact]]) -> str:
    if len(pairs) < 2:
        return ""
    rows = "".join(
        f'<tr><td><a href="#analysis-{i}">{esc(ma.id)}</a></td><td>{esc(ma.measure)}</td>'
        f'<td>{esc(imp.gate.state.value.upper())}</td><td>{esc(LABEL[imp.severity])}</td>'
        f'<td>{esc(fmt_pct(imp.evolution_pct)) if imp.evolution_pct is not None else "—"}</td></tr>'
        for i, (ma, imp) in enumerate(pairs, start=1)
    )
    return ('<div class="scroll"><table class="summary"><thead><tr><th>Analysis</th>'
            '<th>Measure</th><th>Gate</th><th>Verdict</th><th>Change</th></tr></thead>'
            f'<tbody>{rows}</tbody></table></div>')


def render_html(pairs: list[tuple[MetaAnalysis, Impact]]) -> str:
    """The whole report for these (analysis, impact) pairs, as one HTML page."""
    actionable = sum(1 for _, imp in pairs if imp.severity.actionable)
    unverified = sum(1 for _, imp in pairs if imp.severity is Severity.UNVERIFIED)
    noun = "analysis" if len(pairs) == 1 else "analyses"
    lead = f"{len(pairs)} {noun} checked · {actionable} need human review"
    if unverified:
        lead += f" · {unverified} unverified"
    sections = "".join(_analysis_section(i, ma, imp) for i, (ma, imp) in enumerate(pairs, start=1))
    return (
        "<!doctype html>\n"
        '<html lang="en"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        "<title>ReMeta report</title>"
        f"<style>{_CSS}</style></head>"
        '<body><main class="viz-root">'
        '<header><h1>ReMeta report</h1>'
        f'<p class="lead">{esc(lead)}</p></header>'
        f"{_summary(pairs)}{sections}"
        '<footer><p>Generated by ReMeta '
        f'{esc(__version__)}. Every number is a deterministic recalculation from the '
        'study-level data supplied, not a judgement about the papers. Study intervals are '
        '95% Wald intervals on the analysis scale.</p></footer>'
        '<div id="tip" class="tip" role="tooltip" hidden><div class="tip-value"></div>'
        '<div class="tip-label"></div></div>'
        f"</main><script>{_SCRIPT}</script></body></html>\n"
    )


_LIGHT = """
  color-scheme: light;
  --page: #f9f9f7; --surface-1: #fcfcfb; --text-primary: #0b0b0b;
  --text-secondary: #52514e; --muted: #898781; --grid: #e1e0d9; --axis: #c3c2b7;
  --border: rgba(11,11,11,0.10); --series-1: #2a78d6; --series-2: #eb6834;
  --wash: rgba(11,11,11,0.04);
"""

_DARK = """
  color-scheme: dark;
  --page: #0d0d0d; --surface-1: #1a1a19; --text-primary: #f0efec;
  --text-secondary: #c3c2b7; --muted: #898781; --grid: #2c2c2a; --axis: #383835;
  --border: rgba(255,255,255,0.10); --series-1: #3987e5; --series-2: #d95926;
  --wash: rgba(255,255,255,0.05);
"""

_CSS = (
    ":root{--status-good:#0ca30c;--status-warning:#fab219;--status-serious:#ec835a;"
    "--status-critical:#d03b3b;--on-status:#ffffff;--on-warning:#0b0b0b}"
    f".viz-root{{{_LIGHT}}}"
    f"@media (prefers-color-scheme: dark){{:root:where(:not([data-theme=\"light\"])) .viz-root{{{_DARK}}}"
    ":root:where(:not([data-theme=\"light\"])) body{background:#0d0d0d}}"
    f":root[data-theme=\"dark\"] .viz-root{{{_DARK}}}"
    ":root[data-theme=\"dark\"] body{background:#0d0d0d}"
    """
body{margin:0;background:#f9f9f7}
.viz-root{display:block;min-height:100vh;background:var(--page);color:var(--text-primary);
  font:15px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif;padding:24px 16px 48px;
  box-sizing:border-box}
.viz-root>*{max-width:880px;margin-left:auto;margin-right:auto}
h1{font-size:22px;margin:0 0 4px;font-weight:600}
h2{font-size:18px;margin:0 0 4px;font-weight:600}
.lead,.meta,footer{color:var(--text-secondary)}
.meta{margin:0 0 16px;font-size:13px}
.analysis{background:var(--surface-1);border:1px solid var(--border);border-radius:12px;
  padding:20px;margin-top:20px}
.banner{background:var(--status-warning);color:#0b0b0b;font-weight:600;padding:10px 12px;
  border-radius:8px;margin:0 0 16px}
.badge{display:inline-flex;align-items:center;gap:6px;font-weight:600;font-size:13px;
  letter-spacing:.02em;border:1px solid var(--border);border-radius:999px;padding:3px 10px 3px 4px}
.icon{flex:none}
.gate p{margin:6px 0 10px;color:var(--text-secondary);font-size:14px}
.verdict{display:flex;flex-wrap:wrap;align-items:center;gap:10px;margin:14px 0 8px}
.action{color:var(--text-secondary);font-size:14px}
.no-verdict{font-size:14px}
.tiles{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:12px;margin:12px 0}
.tile{border:1px solid var(--border);border-radius:10px;padding:10px 12px}
.tile-label{font-size:13px;color:var(--text-secondary)}
.tile-value{font-size:17px;font-weight:600}
.tile-detail{font-size:12px;color:var(--muted)}
.vitality{font-size:13px;color:var(--text-secondary);margin:4px 0 12px}
.plot{margin:12px 0 0;overflow-x:auto}
.legend{display:flex;flex-wrap:wrap;gap:6px 18px;list-style:none;padding:0;margin:0 0 6px;
  font-size:13px;color:var(--text-secondary)}
.legend li{display:flex;align-items:center;gap:6px}
.forest{width:100%;min-width:620px;height:auto;display:block;font-family:inherit}
.forest text{fill:var(--text-primary);font-size:13px}
.forest .num,.forest .tick{font-variant-numeric:tabular-nums}
.forest .num{font-size:12px;fill:var(--text-secondary)}
.forest .num.strong{fill:var(--text-primary);font-weight:600}
.forest .head{font-size:12px;fill:var(--muted);font-weight:600}
.forest .tick{font-size:11px;fill:var(--muted)}
.forest .tag{fill:var(--text-secondary);font-size:12px}
.forest .excluded-note{fill:var(--muted);font-size:12px;font-style:italic}
.forest .pooled-name{font-weight:600}
.forest .hit{fill:transparent}
.forest g[tabindex]:hover .hit,.forest g[tabindex]:focus .hit{fill:var(--wash)}
.forest g[tabindex]:focus{outline:none}
.forest g[tabindex]:focus-visible .hit{stroke:var(--series-1);stroke-width:1.5}
.forest .grid{stroke:var(--grid);stroke-width:1}
.forest .axis{stroke:var(--axis);stroke-width:1}
.forest .null{stroke:var(--text-secondary);stroke-width:1}
.forest .rule{stroke:var(--grid);stroke-width:1}
.forest .ci{stroke-width:2;stroke-linecap:round}
.forest .ci.mark-retained{stroke:var(--series-1)}
.forest .ci.mark-retracted{stroke:var(--series-2)}
.forest .square,.legend rect{stroke:var(--surface-1);stroke-width:2}
.mark-retained{fill:var(--series-1)}
.mark-retracted{fill:var(--series-2)}
.forest .clip-arrow{stroke:none}
.diamond{stroke:var(--surface-1);stroke-width:2}
.diamond.original{fill:var(--text-secondary)}
.diamond.after{fill:var(--series-1)}
.diamond.published{fill:none;stroke:var(--text-primary);stroke-width:1.5}
.scroll{overflow-x:auto}
table{border-collapse:collapse;font-size:13px;margin:6px 0;min-width:100%}
th,td{text-align:left;padding:5px 10px 5px 0;border-bottom:1px solid var(--grid);white-space:nowrap}
th{color:var(--text-secondary);font-weight:600}
td{font-variant-numeric:tabular-nums}
tr.pooled td{font-weight:600}
.data-view{margin-top:10px}
.data-view summary{cursor:pointer;color:var(--text-secondary);font-size:14px}
.notes{color:var(--text-secondary);font-size:14px;padding-left:20px}
.summary a{color:inherit}
footer{font-size:13px;margin-top:24px}
.tip{position:fixed;z-index:10;pointer-events:none;background:var(--surface-1);
  border:1px solid var(--border);border-radius:8px;padding:6px 10px;
  box-shadow:0 4px 16px rgba(0,0,0,.12);font-size:13px;max-width:320px}
.tip-value{font-weight:600;color:var(--text-primary)}
.tip-label{color:var(--text-secondary)}
@media (forced-colors: active){.mark-retracted,.forest .ci.mark-retracted{stroke-dasharray:none}}
"""
)

# The tooltip enhances and never gates: every value is also in the table.
# Text goes in through textContent only, because it came from an input file.
_SCRIPT = """
(function(){
  var tip=document.getElementById('tip');
  if(!tip){return;}
  var value=tip.querySelector('.tip-value'), label=tip.querySelector('.tip-label');
  function place(x,y){
    var w=tip.offsetWidth, h=tip.offsetHeight;
    var left=Math.min(x+14, window.innerWidth-w-8), top=y+14;
    if(top+h>window.innerHeight-8){top=y-h-14;}
    tip.style.left=Math.max(8,left)+'px'; tip.style.top=Math.max(8,top)+'px';
  }
  function show(el,x,y){
    value.textContent=el.getAttribute('data-value')||'';
    label.textContent=el.getAttribute('data-label')||'';
    tip.hidden=false; place(x,y);
  }
  function hide(){tip.hidden=true;}
  var marks=document.querySelectorAll('.forest [data-value]');
  for(var i=0;i<marks.length;i++){(function(el){
    el.addEventListener('pointermove',function(e){show(el,e.clientX,e.clientY);});
    el.addEventListener('pointerleave',hide);
    el.addEventListener('focus',function(){var r=el.getBoundingClientRect();show(el,r.left+r.width/2,r.top);});
    el.addEventListener('blur',hide);
  })(marks[i]);}
  document.addEventListener('keydown',function(e){if(e.key==='Escape'){hide();}});
})();
"""
