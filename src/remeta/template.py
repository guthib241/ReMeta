"""Starter input files, so nobody has to write the schema from memory.

`remeta template` prints (or writes) a small, valid analysis for a chosen
measure and kind of input, as JSON or as a spreadsheet-style CSV. The
example rows are placeholders to overwrite; every template loads and runs.
"""

from __future__ import annotations

import json
import textwrap

from .model import MEAN_MEASURES, MEASURES, RATE_MEASURES, RATIO_MEASURES, DataError

INPUT_KINDS = ("counts", "interval", "means", "effect")

#: What each kind of input needs from each study, as columns.
COLUMNS = {
    "counts": ["events_treat", "total_treat", "events_control", "total_control"],
    "rate": ["events_treat", "person_time_treat", "events_control", "person_time_control"],
    "interval": ["estimate", "ci_low", "ci_high"],
    "means": ["mean_treat", "sd_treat", "n_treat", "mean_control", "sd_control", "n_control"],
    "effect": ["yi", "vi"],
}

STUDY_IDS = ["Study A 2011", "Study B 2014", "Study C 2018"]


def default_input(measure: str) -> str:
    """The input a paper most often prints for this measure."""
    if measure in MEAN_MEASURES:
        return "means"
    if measure == "HR":
        return "interval"
    return "counts"


def _rows(measure: str, kind: str) -> list[list[float | int]]:
    """Three placeholder studies, centred in their intervals."""
    if kind == "counts" and measure in RATE_MEASURES:
        return [[12, 950.0, 20, 940.0], [8, 1200.0, 15, 1180.0], [30, 2400.0, 41, 2450.0]]
    if kind == "counts":
        return [[12, 100, 20, 100], [8, 120, 15, 118], [30, 250, 41, 245]]
    if kind == "means":
        return [[10.2, 2.1, 40, 11.0, 2.3, 42], [9.8, 1.9, 55, 10.9, 2.2, 53],
                [10.5, 2.4, 30, 10.8, 2.5, 31]]
    if kind == "interval":
        if measure in RATIO_MEASURES:
            return [[0.62, 0.41, 0.94], [0.80, 0.55, 1.16], [0.71, 0.52, 0.97]]
        if measure == "RD":
            return [[-0.08, -0.16, 0.0], [-0.05, -0.12, 0.02], [-0.07, -0.13, -0.01]]
        if measure == "SMD":
            return [[-0.35, -0.75, 0.05], [-0.52, -0.9, -0.14], [-0.12, -0.62, 0.38]]
        return [[-0.8, -1.6, 0.0], [-1.1, -1.9, -0.3], [-0.3, -1.4, 0.8]]
    if measure in RATIO_MEASURES:
        return [[-0.48, 0.045], [-0.22, 0.036], [-0.34, 0.028]]
    return [[-0.8, 0.17], [-1.1, 0.16], [-0.3, 0.31]]


def _check(measure: str, kind: str) -> None:
    if measure not in MEASURES:
        raise DataError(f"unknown measure {measure!r}; use one of {', '.join(sorted(MEASURES))}")
    if kind not in INPUT_KINDS:
        raise DataError(f"unknown input kind {kind!r}; use one of {', '.join(INPUT_KINDS)}")
    if kind == "means" and measure not in MEAN_MEASURES:
        raise DataError(f"group means give an MD or SMD, not a {measure}; try --input interval")
    if kind == "counts" and measure in MEAN_MEASURES | {"HR"}:
        raise DataError(f"a {measure} cannot be computed from counts; try --input interval")


def make_template(measure: str = "RR", kind: str | None = None, csv: bool = False) -> str:
    """A starter file for `measure` with studies given as `kind` of input."""
    kind = kind or default_input(measure)
    _check(measure, kind)
    columns = COLUMNS["rate" if kind == "counts" and measure in RATE_MEASURES else kind]
    rows = _rows(measure, kind)
    analysis_id = "my-review-outcome-1"
    if csv:
        return _csv(analysis_id, measure, columns, rows)
    return _json(analysis_id, measure, columns, rows)


_HOW_TO = (
    "Replace the example studies with yours, one per row, and mark each "
    "retracted study true. Copy the pooled result the review printed into "
    "the reported_ fields: ReMeta checks it reproduces that result before "
    "comparing anything. See the README for every field."
)


def _json(analysis_id: str, measure: str, columns: list[str], rows) -> str:
    studies = []
    for index, (sid, values) in enumerate(zip(STUDY_IDS, rows)):
        study: dict = {"id": sid}
        study.update(zip(columns, values))
        if index == 1:
            study["retracted"] = True
            study["retraction_reason"] = "Data fabrication"
        studies.append(study)
    payload = {
        "id": analysis_id,
        "measure": measure,
        "model": "random",
        "title": "",
        "outcome": "",
        "reported_estimate": None,
        "reported_ci_low": None,
        "reported_ci_high": None,
        "metadata": {"how_to": _HOW_TO},
        "studies": studies,
    }
    return json.dumps(payload, indent=2) + "\n"


def _cell(value) -> str:
    return repr(value) if isinstance(value, float) else str(value)


def _csv(analysis_id: str, measure: str, columns: list[str], rows) -> str:
    lines = [
        "## ReMeta input: one meta-analysis.",
        "## Lines '# key: value' are settings; lines starting '##' are comments.",
        *("## " + line for line in textwrap.wrap(_HOW_TO, width=72)),
        f"# id: {analysis_id}",
        f"# measure: {measure}",
        "# model: random",
        "# reported_estimate:",
        "# reported_ci_low:",
        "# reported_ci_high:",
        ",".join(["id", *columns, "retracted", "retraction_reason"]),
    ]
    for index, (sid, values) in enumerate(zip(STUDY_IDS, rows)):
        retracted, reason = ("true", "Data fabrication") if index == 1 else ("false", "")
        lines.append(",".join([sid, *(_cell(v) for v in values), retracted, reason]))
    return "\n".join(lines) + "\n"
