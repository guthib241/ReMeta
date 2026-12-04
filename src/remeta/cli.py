"""ReMeta command line interface.

    remeta check <file.json>            recompute without retracted studies
    remeta check <file.json> --json     machine-readable output
    remeta check <file.json> --loo      leave-one-out influence table
    remeta check <file.json> --html r.html   also write an HTML report
    remeta fragility <file.json>        which study is each result leaning on
    remeta fingerprint <file.json>      which methods reproduce the published
                                        result, and does the verdict depend on it
    remeta template [--csv]             print a starter input file
    remeta retractions <file.json>      check each study's DOI for a retraction
                                        notice in Crossref (uses the network)

Exit codes (check):
    0  nothing actionable
    1  at least one analysis needs human reassessment
    2  usage or data error
    3  at least one analysis failed the reproduction gate

Exit codes (fingerprint):
    0  every analysis is robust to the method
    1  at least one analysis is method-sensitive
    2  usage or data error
    3  at least one analysis could not be reproduced by any method, or had
       nothing published to compare against
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import os
import sys
import textwrap

from . import __version__
from .impact import (
    SUBSTANTIAL_THRESHOLD,
    Gate,
    GateState,
    Impact,
    Severity,
    analyse,
    fragility,
    leave_one_out,
)
from .fingerprint import Fingerprint, FingerprintVerdict, Method, fingerprint
from .labels import (
    ACTION,
    CI_LABEL,
    LABEL,
    MODEL_LABEL,
    SIMULATED_BANNER,
    SMD_LABEL,
    TAU2_LABEL,
    describe_model,
    fmt_p,
    fmt_pct,
    fmt_range,
    fmt_value,
)
from . import retractions
from .model import MEASURES, DataError, MetaAnalysis, load, to_dict
from .template import INPUT_KINDS, make_template
from .stats import PooledResult, pool_meta

PROG = "remeta"

RULE = "─" * 58

COLOR = {
    Severity.REVERSED: "\033[1;35m",
    Severity.UNPOOLABLE: "\033[1;35m",
    Severity.SIGNIFICANCE: "\033[1;31m",
    Severity.SUBSTANTIAL: "\033[1;33m",
    Severity.MINIMAL: "\033[0;36m",
    Severity.NO_RETRACTIONS: "\033[0;32m",
    Severity.UNVERIFIED: "\033[1;35m",
}

GATE_COLOR = {
    GateState.REPRODUCED: "\033[0;32m",
    GateState.PARTIAL: "\033[0;36m",
    GateState.FAILED: "\033[1;35m",
    GateState.UNANCHORED: "\033[0;33m",
}
RESET = "\033[0m"
BOLD = "\033[1m"
DIM = "\033[2m"

class _HelpFormatter(argparse.RawDescriptionHelpFormatter):
    """Keep the hand-written epilog verbatim, but widen the option column."""

    def __init__(self, prog: str, **kwargs) -> None:
        kwargs.setdefault("max_help_position", 32)
        super().__init__(prog, **kwargs)

    def add_argument(self, action) -> None:
        super().add_argument(action)
        # argparse sizes the help column without allowing for the extra
        # indent it gives subcommand names, so a long command name wraps
        # onto its own line. Reserve that indent.
        if action.nargs == argparse.PARSER:
            try:
                self._action_max_length += self._indent_increment
            except AttributeError:  # pragma: no cover - argparse internals
                pass


# --------------------------------------------------------------------------
# formatting helpers
# --------------------------------------------------------------------------

def paint(text: str, style: str, on: bool) -> str:
    return f"{style}{text}{RESET}" if on else text


def _pooled_block(title: str, result: PooledResult, measure: str, indent: str = "  ") -> list[str]:
    lines = [title]
    lines.append(f"{indent}{measure:<7} {fmt_value(result.estimate)}")
    lines.append(
        f"{indent}{'95% CI':<7} {fmt_range(result.ci_low, result.ci_high)}"
    )
    if result.pi_low is not None and result.pi_high is not None:
        lines.append(
            f"{indent}{'95% PI':<7} {fmt_range(result.pi_low, result.pi_high)}"
        )
    lines.append(f"{indent}{'p':<7} {fmt_p(result.p_value)}")
    lines.append(
        f"{indent}{result.k} studies, I² {result.i_squared:.0f}%, "
        f"τ² {result.tau_squared:.3f}"
    )
    return lines


def _gate_block(gate: Gate, color: bool) -> list[str]:
    """The gate, printed before anything a reader might act on."""
    headline = f"GATE: {gate.state.value.upper()} — {gate.describe()}"
    out = ["GATE: " + paint(
        f"{gate.state.value.upper()}", GATE_COLOR[gate.state], color
    ) + f" — {gate.describe()}" if color else headline]
    for c in gate.comparisons:
        # Full precision here on purpose: rounding is the thing the gate
        # adjudicates, so the forest-plot formatter would hide the evidence.
        mark = " " if c.within else "!"
        out.append(
            f"  {mark} {c.name:<9} published {c.reported:<10.4f} "
            f"computed {c.computed:<10.4f} "
            f"difference {c.difference:+.5f}   tolerance {c.tolerance:g}"
        )
    return out


# --------------------------------------------------------------------------
# human-readable report
# --------------------------------------------------------------------------

def render_analysis(
    ma: MetaAnalysis, impact: Impact, color: bool, show_loo: bool
) -> list[str]:
    """Build the report block for one meta-analysis."""
    out: list[str] = []
    n_retracted = len(ma.retracted_studies)

    if ma.simulated_removal:
        out += textwrap.wrap(SIMULATED_BANNER, width=74)
        out.append("")

    # The gate comes before anything else. A reader who stops after one line
    # must still know whether these numbers are anchored to the paper.
    out += _gate_block(impact.gate, color)
    out.append("")

    out.append(f"Analysis: {paint(ma.id, BOLD, color)}")
    if ma.title:
        out.append(f"Title:    {ma.title}")
    if ma.outcome:
        out.append(f"Outcome:  {ma.outcome}")
    out.append(f"Measure:  {ma.measure}")
    out.append(f"Model:    {describe_model(ma)}")
    out.append(
        f"Studies:  {len(ma.studies)} ({n_retracted} retracted)"
        if n_retracted
        else f"Studies:  {len(ma.studies)} (none retracted)"
    )
    out.append("")

    if impact.original is not None:
        if impact.severity is Severity.UNVERIFIED:
            heading = "What ReMeta computes from these studies"
        elif not n_retracted:
            heading = "Pooled estimate"
        else:
            heading = "Original"
        out += _pooled_block(heading, impact.original, ma.measure)
        out.append("")

    if impact.recalculated is not None:
        out += _pooled_block(
            "After removing retracted studies", impact.recalculated, ma.measure
        )
        out.append("")
    elif impact.severity is Severity.UNPOOLABLE:
        survivors = len(ma.surviving_studies)
        out.append("After removing retracted studies")
        out.append(f"  cannot be pooled — only {survivors} study(ies) remain")
        out.append("")

    out.append("Impact")
    out.append("  " + paint(LABEL[impact.severity], COLOR[impact.severity], color))
    if impact.severity is Severity.NO_RETRACTIONS:
        out.append("  No study in this file is marked retracted, so there is "
                   "nothing to remove.")
    if impact.severity is Severity.UNVERIFIED:
        out.append("  No verdict is issued. The gate above did not pass, so a "
                   "recalculation")
        out.append("  would not tell you anything about the published review.")
    if impact.evolution_pct is not None:
        out.append(f"  Change in estimate: {fmt_pct(impact.evolution_pct)}")
    if impact.removed:
        out.append(f"  Retracted weight:   {impact.retracted_weight_pct:.1f}%")
        out.append(f"  Removed:            {', '.join(impact.removed)}")
    if impact.removed and impact.vitality is not None:
        met = impact.vitality.criteria_met()
        out.append(f"  VITALITY criteria:  {', '.join(met) if met else 'none met'}")
    for note in impact.notes:
        out += _wrap_note(note)
    out.append("")

    if show_loo:
        out += _loo_block(ma, color)

    out.append(f"Action: {ACTION[impact.severity]}")
    return out


def _wrap_note(note: str) -> list[str]:
    """Wrap a note so a long explanation stays readable in a terminal."""
    return textwrap.wrap(
        note, width=74, initial_indent="  Note: ", subsequent_indent="        "
    ) or ["  Note: " + note]


def _loo_block(ma: MetaAnalysis, color: bool) -> list[str]:
    results = leave_one_out(ma)
    out = ["Leave-one-out influence"]
    if not results:
        out.append("  too few studies to assess")
        out.append("")
        return out
    base = pool_meta(ma).estimate
    rows = []
    for sid, res in results.items():
        shift = 100.0 * (res.estimate - base) / abs(base) if base else 0.0
        rows.append((abs(shift), sid, res.estimate, shift))
    width = min(34, max(len(r[1]) for r in rows))
    for _, sid, est, shift in sorted(rows, key=lambda r: -r[0]):
        label = sid if len(sid) <= width else sid[: width - 1] + "…"
        out.append(f"  without {label:<{width}}  {fmt_value(est)}  ({fmt_pct(shift)})")
    out.append("")
    return out


# --------------------------------------------------------------------------
# commands
# --------------------------------------------------------------------------

def _use_color(args) -> bool:
    if args.no_color or os.environ.get("NO_COLOR"):
        return False
    return sys.stdout.isatty()


def _load_all(paths: list[str]) -> list[MetaAnalysis]:
    analyses: list[MetaAnalysis] = []
    for path in paths:
        analyses.extend(load(path))
    seen: set[str] = set()
    for ma in analyses:
        if ma.id in seen:
            raise DataError(
                f"two meta-analyses share the id {ma.id!r}; ids must be unique "
                f"across all input files"
            )
        seen.add(ma.id)
    return analyses


def _check_report_path(target: str, inputs: list[str]) -> None:
    """Refuse a report path that is not .html, or that is one of the inputs."""
    if not target.lower().endswith((".html", ".htm")):
        raise DataError(f"the report must be an .html file, got {target}")
    resolved = os.path.realpath(target)
    if any(os.path.realpath(path) == resolved for path in inputs):
        raise DataError(f"{target} is one of the input files; the report would overwrite it")


def _write_report(target: str, results) -> None:
    from .report import render_html

    try:
        with open(target, "w", encoding="utf-8") as handle:
            handle.write(render_html(results))
    except OSError as exc:
        raise DataError(f"could not write {target}: {exc.strerror or exc}") from None
    print(f"wrote {target}", file=sys.stderr)


def cmd_check(args) -> int:
    try:
        if args.html is not None:
            _check_report_path(args.html, args.path)
        analyses = _load_all(args.path)
        results = [(ma, analyse(ma, substantial_threshold=args.threshold))
                   for ma in analyses]
    except DataError as exc:
        return _fail(exc)

    # Anchored verdicts first, most severe first within each group. An
    # unanchored verdict has nothing holding it to a published paper, so it
    # never outranks one that does.
    results.sort(key=lambda pair: (pair[1].gate.anchored, pair[1].severity.rank),
                 reverse=True)

    if args.json:
        _emit_json(results)
    else:
        _emit_text(results, _use_color(args), args.loo)
    if args.html is not None:
        try:
            _write_report(args.html, results)
        except DataError as exc:
            return _fail(exc)

    if any(imp.severity is Severity.UNVERIFIED for _, imp in results):
        # The strongest thing we can say about this batch is that part of it
        # could not be verified, so that outranks an actionable verdict.
        return 3
    return 1 if any(imp.severity.actionable for _, imp in results) else 0


def _emit_text(results, color: bool, show_loo: bool) -> None:
    print()
    print(paint("ReMeta", BOLD, color) + paint(f" {__version__}", DIM, color))
    print(RULE)
    print()
    for index, (ma, impact) in enumerate(results):
        if index:
            print(RULE)
            print()
        print("\n".join(render_analysis(ma, impact, color, show_loo)))
        print()
    actionable = [imp for _, imp in results if imp.severity.actionable]
    unverified = [imp for _, imp in results if imp.severity is Severity.UNVERIFIED]
    print(RULE)
    noun = "analysis" if len(results) == 1 else "analyses"
    verb = "needs" if len(actionable) == 1 else "need"
    line = f"{len(results)} {noun} checked · {len(actionable)} {verb} human review"
    if unverified:
        line += f" · {len(unverified)} unverified"
    print(line)
    print()


def _pooled_dict(result: PooledResult | None) -> dict | None:
    if result is None:
        return None
    return {
        "estimate": round(result.estimate, 6),
        "ci_low": round(result.ci_low, 6),
        "ci_high": round(result.ci_high, 6),
        "p_value": result.p_value,
        "k": result.k,
        "i_squared": round(result.i_squared, 2),
        "tau_squared": round(result.tau_squared, 6),
        "q": round(result.q, 4),
        "q_df": result.q_df,
        "model": result.model,
        "pooling": result.pooling,
        "tau2_method": result.tau2_method,
        "ci_method": result.ci_method,
        "t_df": result.df,
        "pi_low": None if result.pi_low is None else round(result.pi_low, 6),
        "pi_high": None if result.pi_high is None else round(result.pi_high, 6),
        "excluded": result.excluded,
        "warnings": result.warnings,
    }


def _emit_json(results) -> None:
    payload = {
        "tool": "remeta",
        "version": __version__,
        "results": [
            {
                "meta_analysis": ma.id,
                "title": ma.title,
                "outcome": ma.outcome,
                "measure": ma.measure,
                "model": ma.model,
                "smd_method": ma.smd_method if ma.measure == "SMD" else None,
                "primary_outcome": ma.is_primary_outcome,
                "simulated_removal": ma.simulated_removal,
                "banner": SIMULATED_BANNER if ma.simulated_removal else None,
                "severity": imp.severity.value,
                "actionable": imp.severity.actionable,
                "action": ACTION[imp.severity],
                "removed": imp.removed,
                "retracted_weight_pct": round(imp.retracted_weight_pct, 2),
                "evolution_pct": (
                    round(imp.evolution_pct, 3) if imp.evolution_pct is not None else None
                ),
                "lost_significance": imp.lost_significance,
                "gained_significance": imp.gained_significance,
                "direction_reversed": imp.direction_reversed,
                "within_original_ci": imp.within_original_ci,
                "vitality": None if imp.vitality is None else imp.vitality.as_dict(),
                "gate": _gate_dict(imp.gate),
                "original": _pooled_dict(imp.original),
                "recalculated": _pooled_dict(imp.recalculated),
                "notes": imp.notes,
            }
            for ma, imp in results
        ],
    }
    print(json.dumps(payload, indent=2))


def _gate_dict(gate: Gate) -> dict:
    """The gate, as a pipeline reads it. This is the critical one.

    JSON is what an automated consumer acts on, so the gate state travels
    with every result and an unverified analysis carries actionable=false.
    """
    return {
        "state": gate.state.value,
        "ok": gate.ok,
        "anchored": gate.anchored,
        "rule": gate.rule,
        "rules_passed": list(gate.rules_passed),
        "description": gate.describe(),
        "comparisons": [
            {
                "name": c.name,
                "reported": c.reported,
                "computed": round(c.computed, 6),
                "difference": round(c.difference, 6),
                "tolerance": c.tolerance,
                "within": c.within,
            }
            for c in gate.comparisons
        ],
    }


def cmd_fragility(args) -> int:
    try:
        analyses = _load_all(args.path)
        rows = [(ma, *fragility(ma)) for ma in analyses]
    except DataError as exc:
        return _fail(exc)

    color = _use_color(args)
    print()
    print(paint("ReMeta fragility", BOLD, color))
    print(RULE)
    print()
    print("Which single study is each pooled result leaning on?")
    print("This needs no retraction to have happened.")
    print()
    for ma, worst, shift in rows:
        print(f"Analysis: {paint(ma.id, BOLD, color)}")
        if worst is None:
            print("  too few studies to assess (leave-one-out needs at least 3)")
        else:
            fragile = abs(shift) >= args.threshold
            print(f"  Most influential study: {worst}")
            print(f"  Estimate moves {fmt_pct(shift)} if it is removed")
            verdict = (
                f"fragile at the {args.threshold:g}% threshold"
                if fragile
                else f"robust at the {args.threshold:g}% threshold"
            )
            print("  " + paint(
                verdict,
                COLOR[Severity.SUBSTANTIAL] if fragile else COLOR[Severity.NO_RETRACTIONS],
                color,
            ))
        print()
    return 0


SHORT_TAU2 = {"DL": "DerSimonian-Laird", "REML": "REML", "ML": "ML", "PM": "Paule-Mandel"}
SHORT_CI = {"wald": "Wald", "hksj": "Hartung-Knapp"}
SHORT_SMD = {"revman5": "Hedges' g (RevMan 5)", "metafor": "Hedges' g (exact)", "cohen": "Cohen's d"}

FINGERPRINT_VERDICT = {
    FingerprintVerdict.ROBUST: (
        "ROBUST",
        "the verdict does not depend on which of these methods the review used",
    ),
    FingerprintVerdict.METHOD_SENSITIVE: (
        "METHOD-SENSITIVE",
        "the published numbers cannot tell these methods apart, and they "
        "reach different verdicts; check the review's methods section and "
        "declare the method it used",
    ),
    FingerprintVerdict.NOT_REPRODUCED: (
        "NOT REPRODUCED",
        "no method reproduces the published result; check the input against "
        "the published forest plot",
    ),
    FingerprintVerdict.UNANCHORED: (
        "UNANCHORED",
        "nothing published to compare against; add reported_estimate and the "
        "interval",
    ),
}

FINGERPRINT_COLOR = {
    FingerprintVerdict.ROBUST: COLOR[Severity.NO_RETRACTIONS],
    FingerprintVerdict.METHOD_SENSITIVE: COLOR[Severity.SIGNIFICANCE],
    FingerprintVerdict.NOT_REPRODUCED: COLOR[Severity.UNVERIFIED],
    FingerprintVerdict.UNANCHORED: COLOR[Severity.UNVERIFIED],
}


def short_method(method: Method, ma: MetaAnalysis) -> str:
    """A method in a few words, for the fingerprint table."""
    if method.pooling == "Peto":
        parts = ["fixed", "Peto"]
    elif method.pooling == "MH":
        parts = [method.model, "Mantel-Haenszel"]
        if method.model == "random":
            parts.append(SHORT_TAU2[method.tau2_method])
    elif method.model == "fixed":
        parts = ["fixed", "inverse variance"]
        if method.ci_method != "wald":
            parts.append(SHORT_CI[method.ci_method])
    else:
        parts = ["random", SHORT_TAU2[method.tau2_method], SHORT_CI[method.ci_method]]
    if ma.uses_means:
        parts.append(SHORT_SMD[method.smd_method])
    if method.include_double_zero:
        parts.append("double zeros pooled")
    return " · ".join(parts)


def _published(ma: MetaAnalysis) -> str:
    if ma.reported_estimate is None:
        return "nothing reported"
    text = f"{ma.measure} {fmt_value(ma.reported_estimate)}"
    if ma.reported_ci_low is not None and ma.reported_ci_high is not None:
        text += f" ({fmt_range(ma.reported_ci_low, ma.reported_ci_high)})"
    return text


def render_fingerprint(result: Fingerprint, color: bool) -> list[str]:
    ma = result.meta_analysis
    out = []
    if ma.simulated_removal:
        out += [paint(SIMULATED_BANNER, COLOR[Severity.UNVERIFIED], color), ""]
    out.append(f"Analysis:   {paint(ma.id, BOLD, color)}")
    out.append(f"Published:  {_published(ma)}")
    out.append("")

    labels = [short_method(a.method, ma) for a in result.attempts]
    width = max(len(label) for label in labels)
    for attempt, label in zip(result.attempts, labels):
        mark = "✓" if attempt.reproduced else "✗"
        if attempt.error is not None:
            numbers = "—"
            verdict = paint(f"cannot compute: {attempt.error}", DIM, color)
        else:
            assert attempt.impact is not None and attempt.impact.original is not None
            pooled = attempt.impact.original
            numbers = (f"{fmt_value(pooled.estimate)} "
                       f"({fmt_range(pooled.ci_low, pooled.ci_high)})")
            if attempt.reproduced:
                severity = attempt.impact.severity
                verdict = paint(LABEL[severity], COLOR[severity], color)
            else:
                verdict = paint("not reproduced", DIM, color)
        line = f"  {mark}  {label:<{width}}  {numbers:<18}  {verdict}"
        if attempt.method.declared:
            line += paint("  · declared", DIM, color)
        out.append(line.rstrip())
    out.append("")

    reproducing = result.reproducing
    tried = len(result.attempts)
    if result.verdict is FingerprintVerdict.ROBUST:
        (severity,) = result.verdicts
        n = len(reproducing)
        if n == 1:
            out.append(f"Reproduced by 1 of {tried} methods, which identifies the "
                       f"method. Its verdict: {LABEL[severity]}.")
        else:
            out.append(f"Reproduced by {n} of {tried} methods, and all {n} reach the "
                       f"same verdict: {LABEL[severity]}.")
    elif result.verdict is FingerprintVerdict.METHOD_SENSITIVE:
        split = ", ".join(f"{count} {LABEL[sev]}" for sev, count in
                          sorted(result.verdicts.items(), key=lambda kv: -kv[0].rank))
        out.append(f"Reproduced by {len(reproducing)} of {tried} methods, which "
                   f"disagree: {split}.")
    if reproducing and not result.declared.reproduced:
        out.append("The method the file declares does not reproduce the published "
                   "result; the ones marked ✓ do.")
    name, meaning = FINGERPRINT_VERDICT[result.verdict]
    lines = textwrap.wrap(f"Fingerprint: {name} — {meaning}.", width=78,
                          subsequent_indent="  ", break_on_hyphens=False)
    lines[0] = lines[0].replace(
        name, paint(name, FINGERPRINT_COLOR[result.verdict], color), 1)
    return out + lines


def cmd_fingerprint(args) -> int:
    try:
        analyses = _load_all(args.path)
        results = [fingerprint(ma, substantial_threshold=args.threshold)
                   for ma in analyses]
    except DataError as exc:
        return _fail(exc)

    if args.json:
        _emit_fingerprint_json(results)
    else:
        color = _use_color(args)
        print()
        print(paint("ReMeta", BOLD, color)
              + paint(f" {__version__} · method fingerprint", DIM, color))
        print(RULE)
        print()
        for index, result in enumerate(results):
            if index:
                print(RULE)
                print()
            print("\n".join(render_fingerprint(result, color)))
            print()
        print(RULE)
        counts: dict[FingerprintVerdict, int] = {}
        for result in results:
            counts[result.verdict] = counts.get(result.verdict, 0) + 1
        noun = "analysis" if len(results) == 1 else "analyses"
        tally = " · ".join(f"{n} {FINGERPRINT_VERDICT[v][0].lower()}"
                           for v, n in counts.items())
        print(f"{len(results)} {noun} fingerprinted · {tally}")
        print()

    verdicts = {r.verdict for r in results}
    if verdicts & {FingerprintVerdict.NOT_REPRODUCED, FingerprintVerdict.UNANCHORED}:
        return 3
    return 1 if FingerprintVerdict.METHOD_SENSITIVE in verdicts else 0


def _emit_fingerprint_json(results: list[Fingerprint]) -> None:
    payload = {
        "tool": "remeta",
        "version": __version__,
        "command": "fingerprint",
        "results": [_fingerprint_dict(r) for r in results],
    }
    print(json.dumps(payload, indent=2))


def _fingerprint_dict(result: Fingerprint) -> dict:
    ma = result.meta_analysis
    methods = []
    for attempt in result.attempts:
        m = attempt.method
        pooled = attempt.impact.original if attempt.impact is not None else None
        methods.append({
            "model": m.model,
            "pooling": m.pooling,
            "tau2_method": m.tau2_method if m.model == "random" else None,
            "ci_method": m.ci_method,
            "smd_method": m.smd_method if ma.uses_means else None,
            "include_double_zero": m.include_double_zero,
            "label": describe_model(m.apply(ma)),
            "declared": m.declared,
            "reproduced": attempt.reproduced,
            "gate": attempt.impact.gate.state.value if attempt.impact is not None else None,
            "estimate": None if pooled is None else round(pooled.estimate, 6),
            "ci_low": None if pooled is None else round(pooled.ci_low, 6),
            "ci_high": None if pooled is None else round(pooled.ci_high, 6),
            "severity": (attempt.impact.severity.value
                         if attempt.reproduced and attempt.impact is not None else None),
            "error": attempt.error,
        })
    return {
        "meta_analysis": ma.id,
        "measure": ma.measure,
        "published": {
            "estimate": ma.reported_estimate,
            "ci_low": ma.reported_ci_low,
            "ci_high": ma.reported_ci_high,
        },
        "simulated_removal": ma.simulated_removal,
        "verdict": result.verdict.value,
        "tried": len(result.attempts),
        "reproduced_by": len(result.reproducing),
        "verdicts": {sev.value: n for sev, n in result.verdicts.items()},
        "methods": methods,
    }


def cmd_template(args) -> int:
    try:
        text = make_template(args.measure, args.input, csv=args.csv)
    except DataError as exc:
        return _fail(exc)
    if args.output is None:
        sys.stdout.write(text)
        return 0
    target = args.output
    if os.path.exists(target):
        return _fail(DataError(f"{target} already exists; choose another name"))
    try:
        with open(target, "x", encoding="utf-8") as handle:
            handle.write(text)
    except OSError as exc:
        return _fail(DataError(f"could not write {target}: {exc.strerror or exc}"))
    print(f"wrote {target}", file=sys.stderr)
    return 0


RETRACTION_MARK = {
    retractions.LookupStatus.RETRACTED: "✗",
    retractions.LookupStatus.CONCERN: "!",
    retractions.LookupStatus.CLEAR: "✓",
    retractions.LookupStatus.NOT_FOUND: "?",
    retractions.LookupStatus.NO_DOI: "·",
    retractions.LookupStatus.FAILED: "?",
}


def _describe_lookup(lookup, marked: bool) -> str:
    status = retractions.LookupStatus
    if lookup.status is status.RETRACTED:
        text = f"RETRACTED: {retractions.retraction_reason(lookup)}"
        return text + ("" if marked else "; not marked retracted in the file")
    if lookup.status is status.CONCERN:
        kinds = ", ".join(n.label for n in lookup.notices
                          if n.type in retractions.CONCERN_TYPES)
        return f"{kinds} recorded; a person should judge it"
    if lookup.status is status.CLEAR:
        extra = ""
        if lookup.notices:
            extra = " (" + ", ".join(sorted({n.label for n in lookup.notices})) + " only)"
        note = "no retraction recorded" + extra
        return note + ("; marked retracted in the file, so check the file" if marked else "")
    if lookup.status is status.NOT_FOUND:
        return "Crossref has no record of this DOI"
    if lookup.status is status.NO_DOI:
        return "no DOI, so it could not be checked"
    return f"could not check: {lookup.error}"


def cmd_retractions(args) -> int:
    try:
        if args.write is not None:
            if not args.write.lower().endswith(".json"):
                raise DataError(f"the marked copy must be a .json file, got {args.write}")
            if os.path.exists(args.write):
                raise DataError(f"{args.write} already exists; choose another name")
        analyses = _load_all(args.path)
    except DataError as exc:
        return _fail(exc)

    fetch = retractions.default_fetch(mailto=args.mailto)
    results = [(ma, retractions.check_analysis(ma, fetch)) for ma in analyses]

    unmarked = failed = 0
    for ma, lookups in results:
        marked = {s.id: s.retracted for s in ma.studies}
        unmarked += sum(1 for lk in lookups if lk.retracted and not marked[lk.study_id])
        failed += sum(1 for lk in lookups if lk.status is retractions.LookupStatus.FAILED)

    if args.json:
        _emit_retractions_json(results)
    else:
        color = _use_color(args)
        print()
        print(paint("ReMeta", BOLD, color)
              + paint(f" {__version__} · retraction check (Crossref)", DIM, color))
        print(RULE)
        print()
        for ma, lookups in results:
            marked = {s.id: s.retracted for s in ma.studies}
            print(f"Analysis: {paint(ma.id, BOLD, color)}")
            for lookup in lookups:
                mark = RETRACTION_MARK[lookup.status]
                doi = f" doi:{lookup.doi}" if lookup.doi else ""
                line = f"  {mark} {lookup.study_id}{doi}"
                print(line)
                for wrapped in textwrap.wrap(_describe_lookup(lookup, marked[lookup.study_id]),
                                             width=72):
                    style = (COLOR[Severity.REVERSED] if lookup.retracted
                             and not marked[lookup.study_id] else DIM)
                    print("      " + paint(wrapped, style, color))
            print()
        print(RULE)
        checked = sum(len(lk) for _, lk in results)
        found = sum(1 for _, lks in results for lk in lks if lk.retracted)
        summary = f"{checked} studies checked · {found} retracted · {unmarked} not marked in the file"
        if failed:
            summary += f" · {failed} could not be checked"
        print(summary)
        print("Retraction notices come from Crossref, including records from the "
              "Retraction Watch database.")
        print()

    if args.write is not None:
        marked_copies = [to_dict(retractions.mark_retractions(ma, lookups))
                         for ma, lookups in results]
        payload = marked_copies[0] if len(marked_copies) == 1 else marked_copies
        try:
            with open(args.write, "x", encoding="utf-8") as handle:
                json.dump(payload, handle, indent=2, ensure_ascii=False)
                handle.write("\n")
        except OSError as exc:
            return _fail(DataError(f"could not write {args.write}: {exc.strerror or exc}"))
        print(f"wrote {args.write}", file=sys.stderr)

    if failed:
        return 3
    return 1 if unmarked else 0


def _emit_retractions_json(results) -> None:
    payload = {
        "tool": "remeta",
        "version": __version__,
        "command": "retractions",
        "source": "Crossref (api.crossref.org), including Retraction Watch records",
        "results": [
            {
                "meta_analysis": ma.id,
                "studies": [
                    {
                        "id": lk.study_id,
                        "doi": lk.doi,
                        "status": lk.status.value,
                        "marked_in_file": next(s.retracted for s in ma.studies
                                               if s.id == lk.study_id),
                        "notices": [dataclasses.asdict(n) for n in lk.notices],
                        "error": lk.error,
                    }
                    for lk in lookups
                ],
            }
            for ma, lookups in results
        ],
    }
    print(json.dumps(payload, indent=2))


def _fail(exc: DataError) -> int:
    print(f"{PROG}: error: {exc}", file=sys.stderr)
    return 2


# --------------------------------------------------------------------------
# argument parsing
# --------------------------------------------------------------------------

DESCRIPTION = """\
Reassess meta-analysis results after study retractions.

ReMeta reproduces a published pooled estimate, removes the studies marked as
retracted, recalculates, and reports whether the conclusion actually changed.
Every number is a deterministic recalculation from the study-level data you
supply, not a judgement about the papers.
"""

EPILOG = """\
examples:
  remeta check data/examples/example-significance-loss.json
  remeta check data/examples/example-direction-reversal.json
  remeta check data/bcg_colditz_1994.json
  remeta check data/examples/*.json --json
  remeta check data/examples/example-significance-loss.json --loo
  remeta check data/examples/*.json --html report.html
  remeta fragility data/bcg_colditz_1994.json
  remeta fingerprint data/examples/example-significance-loss.json
  remeta template --csv --output my-review.csv
  remeta retractions my-review.json --write my-review-marked.json

exit codes (check):
  0  nothing needs human review
  1  at least one analysis needs human review
  2  usage or data error
  3  at least one analysis failed the reproduction gate, so no verdict
     could be issued for it

Input is a JSON file describing one meta-analysis, or a list of them. See the
README for the schema and data/examples for working files.
"""


FINGERPRINT_EPILOG = """\
verdicts:
  ROBUST            every reproducing method reaches the same verdict
  METHOD-SENSITIVE  reproducing methods disagree about the retraction
  NOT REPRODUCED    no method reproduces the published result
  UNANCHORED        nothing published to compare against

exit codes:
  0  every analysis is robust to the method
  1  at least one analysis is method-sensitive
  2  usage or data error
  3  at least one analysis was not reproduced by any method, or had
     nothing published to compare against
"""


RETRACTIONS_EPILOG = """\
exit codes:
  0  every retraction Crossref records is marked in the file
  1  Crossref records a retraction the file does not mark
  2  usage or data error
  3  at least one DOI could not be checked (no network, or Crossref busy)
"""


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog=PROG,
        description=DESCRIPTION,
        epilog=EPILOG,
        formatter_class=_HelpFormatter,
    )
    parser.add_argument(
        "--version", action="version", version=f"{PROG} {__version__}",
        help="show the version and exit",
    )
    sub = parser.add_subparsers(dest="command", metavar="COMMAND", required=True)

    check = sub.add_parser(
        "check",
        help="recalculate an analysis without its retracted studies",
        description=(
            "Reproduce the pooled estimate, remove the studies marked "
            '"retracted": true, recalculate, and classify what changed.'
        ),
        formatter_class=_HelpFormatter,
        epilog=EPILOG,
    )
    check.add_argument(
        "path", nargs="+", metavar="FILE",
        help="JSON file(s) describing one or more meta-analyses",
    )
    check.add_argument(
        "--json", action="store_true",
        help="print machine-readable JSON instead of a report",
    )
    check.add_argument(
        "--loo", action="store_true",
        help="also show a leave-one-out influence table",
    )
    check.add_argument(
        "--threshold", type=float, default=SUBSTANTIAL_THRESHOLD, metavar="PCT",
        help="percent change in the estimate counted as substantial "
             f"(default: {SUBSTANTIAL_THRESHOLD:g})",
    )
    check.add_argument(
        "--html", metavar="FILE",
        help="also write a self-contained HTML report with forest plots to FILE",
    )
    check.add_argument("--no-color", action="store_true", help="disable coloured output")
    check.set_defaults(func=cmd_check)

    frag = sub.add_parser(
        "fragility",
        help="find the load-bearing study in each analysis",
        description=(
            "Report, for each analysis, which single study the pooled result "
            "depends on most. Useful before any retraction has happened."
        ),
        formatter_class=_HelpFormatter,
    )
    frag.add_argument(
        "path", nargs="+", metavar="FILE",
        help="JSON file(s) describing one or more meta-analyses",
    )
    frag.add_argument(
        "--threshold", type=float, default=20.0, metavar="PCT",
        help="percent shift at which a result is called fragile (default: 20)",
    )
    frag.add_argument("--no-color", action="store_true", help="disable coloured output")
    frag.set_defaults(func=cmd_fragility)

    fp = sub.add_parser(
        "fingerprint",
        help="find which methods reproduce the published result",
        description=(
            "Run every method ReMeta implements that the data allow, keep the "
            "ones that reproduce the published estimate and interval, and "
            "report whether they agree on the retraction verdict."
        ),
        formatter_class=_HelpFormatter,
        epilog=FINGERPRINT_EPILOG,
    )
    fp.add_argument(
        "path", nargs="+", metavar="FILE",
        help="JSON file(s) describing one or more meta-analyses",
    )
    fp.add_argument(
        "--json", action="store_true",
        help="print machine-readable JSON instead of a report",
    )
    fp.add_argument(
        "--threshold", type=float, default=SUBSTANTIAL_THRESHOLD, metavar="PCT",
        help="percent change in the estimate counted as substantial "
             f"(default: {SUBSTANTIAL_THRESHOLD:g})",
    )
    fp.add_argument("--no-color", action="store_true", help="disable coloured output")
    fp.set_defaults(func=cmd_fingerprint)

    tpl = sub.add_parser(
        "template",
        help="print a starter input file to fill in",
        description=(
            "Print a small, valid analysis to start from: three placeholder "
            "studies for the chosen measure and kind of input, with the "
            "published-result fields left for you to fill in."
        ),
        formatter_class=_HelpFormatter,
    )
    tpl.add_argument(
        "--measure", default="RR", choices=sorted(MEASURES), metavar="MEASURE",
        help=f"effect measure: {', '.join(sorted(MEASURES))} (default: RR)",
    )
    tpl.add_argument(
        "--input", choices=INPUT_KINDS, metavar="KIND",
        help="how studies are given: counts, interval, means or effect "
             "(default: what papers usually print for the measure)",
    )
    tpl.add_argument("--csv", action="store_true", help="a spreadsheet-style CSV instead of JSON")
    tpl.add_argument(
        "--output", metavar="FILE",
        help="write to FILE instead of printing; an existing file is never overwritten",
    )
    tpl.set_defaults(func=cmd_template)

    ret = sub.add_parser(
        "retractions",
        help="look up each study's DOI for a retraction notice (uses the network)",
        description=(
            "Ask Crossref about every study that has a DOI, report retraction "
            "notices, expressions of concern and corrections, and compare them "
            "with the file's 'retracted' flags. This is the only ReMeta command "
            "that uses the network."
        ),
        formatter_class=_HelpFormatter,
        epilog=RETRACTIONS_EPILOG,
    )
    ret.add_argument(
        "path", nargs="+", metavar="FILE",
        help="JSON or CSV file(s) describing one or more meta-analyses",
    )
    ret.add_argument("--json", action="store_true",
                     help="print machine-readable JSON instead of a report")
    ret.add_argument(
        "--write", metavar="FILE",
        help="save a copy with every retraction Crossref reports marked; "
             "must be a new .json file",
    )
    ret.add_argument(
        "--mailto", metavar="EMAIL",
        help="contact address to send to Crossref, as it asks of regular users; "
             "nothing is sent unless you give one",
    )
    ret.add_argument("--no-color", action="store_true", help="disable coloured output")
    ret.set_defaults(func=cmd_retractions)

    return parser


def main(argv: list[str] | None = None) -> int:
    """Entry point. Returns the process exit code."""
    parser = build_parser()
    if argv is None:
        argv = sys.argv[1:]
    if not argv:
        parser.print_help()
        return 2
    args = parser.parse_args(argv)
    try:
        return args.func(args)
    except BrokenPipeError:  # e.g. `remeta check ... | head`
        return 0
    except KeyboardInterrupt:
        return 130


if __name__ == "__main__":
    sys.exit(main())
