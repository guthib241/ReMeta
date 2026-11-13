"""Which methods reproduce a published result, and does the verdict depend on it?

A methods section often does not say which tau-squared estimator, interval
method or pooling method produced a forest plot, and programs differ in
their defaults. The reproduction gate already refuses a verdict it cannot
anchor to the published numbers. The fingerprint goes one step further: it
runs every method ReMeta implements that the data allow, keeps the methods
whose result passes the gate, and compares their verdicts.

  ROBUST            every reproducing method reaches the same verdict, so
                    the conclusion does not hinge on the unknown method
  METHOD_SENSITIVE  the published numbers cannot tell the reproducing
                    methods apart, and they disagree about the retraction
  NOT_REPRODUCED    no method reproduces the published result
  UNANCHORED        nothing published to compare against

Two-decimal reporting usually leaves several methods within tolerance, so
"which method did the review use" often has no single answer. What matters
is whether the answer to the retraction question depends on it.
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field
from enum import Enum

from .impact import SUBSTANTIAL_THRESHOLD, Impact, Severity, analyse
from .model import CI_METHODS, MH_MEASURES, SMD_METHODS, TAU2_METHODS, DataError, MetaAnalysis


@dataclass(frozen=True)
class Method:
    """One complete set of method choices for an analysis."""

    model: str
    pooling: str = "IV"
    tau2_method: str = "DL"
    ci_method: str = "wald"
    smd_method: str = "revman5"
    include_double_zero: bool = False
    # Whether this is the method the input file declares.
    declared: bool = field(default=False, compare=False)

    @classmethod
    def of(cls, ma: MetaAnalysis, declared: bool = False) -> "Method":
        return cls(ma.model, ma.pooling, ma.tau2_method, ma.ci_method,
                   ma.smd_method, ma.include_double_zero, declared)

    @property
    def key(self) -> tuple:
        """What distinguishes one method's numbers from another's.

        A fixed-effect estimate does not depend on the tau-squared estimator,
        so that choice is left out for fixed models.
        """
        tau2 = self.tau2_method if self.model == "random" else None
        return (self.model, self.pooling, tau2, self.ci_method,
                self.smd_method, self.include_double_zero)

    def apply(self, ma: MetaAnalysis) -> MetaAnalysis:
        """`ma` with these method choices in place of its own."""
        return dataclasses.replace(
            ma,
            model=self.model,
            pooling=self.pooling,
            tau2_method=self.tau2_method,
            ci_method=self.ci_method,
            smd_method=self.smd_method,
            include_double_zero=self.include_double_zero,
        )


def candidate_methods(ma: MetaAnalysis) -> list[Method]:
    """Every method ReMeta implements that this analysis's data allow.

    Inverse variance always: fixed effect, and random effects under each
    tau-squared estimator with each interval method. Mantel-Haenszel, fixed
    and random, when every study is a 2x2 table and the measure is an OR, RR
    or RD; Peto for an OR from tables. Each SMD convention when the SMD is
    computed from group means. With and without no-event and all-event
    studies when there are any, except where one cannot be included. The
    method the file declares is always among them, marked.
    """
    smd_options = SMD_METHODS if ma.uses_means else (ma.smd_method,)
    has_double_zero = any(s.is_double_zero or s.is_all_events for s in ma.studies)
    dz_options = (False, True) if has_double_zero else (ma.include_double_zero,)
    all_tables = all(s.has_table for s in ma.studies)

    methods: list[Method] = []
    for smd in smd_options:
        for dz in dz_options:
            if dz and ma.measure == "RD":
                continue  # zero variance: a risk difference cannot include one
            methods.append(Method("fixed", "IV", "DL", "wald", smd, dz))
            for tau2 in TAU2_METHODS:
                for ci in CI_METHODS:
                    methods.append(Method("random", "IV", tau2, ci, smd, dz))
            if all_tables and ma.measure in MH_MEASURES:
                methods.append(Method("fixed", "MH", "DL", "wald", smd, dz))
                methods.append(Method("random", "MH", "DL", "wald", smd, dz))
            if all_tables and ma.measure == "OR" and not dz:
                methods.append(Method("fixed", "Peto", "DL", "wald", smd, dz))

    declared = Method.of(ma, declared=True)
    keys = [m.key for m in methods]
    if declared.key in keys:
        index = keys.index(declared.key)
        methods[index] = dataclasses.replace(methods[index], declared=True)
    else:
        methods.insert(0, declared)
    return methods


@dataclass
class Attempt:
    """One method run against the published result."""

    method: Method
    impact: Impact | None = None
    error: str | None = None

    @property
    def reproduced(self) -> bool:
        return self.impact is not None and self.impact.gate.ok


class FingerprintVerdict(str, Enum):
    ROBUST = "robust"
    METHOD_SENSITIVE = "method_sensitive"
    NOT_REPRODUCED = "not_reproduced"
    UNANCHORED = "unanchored"


@dataclass
class Fingerprint:
    meta_analysis: MetaAnalysis
    attempts: list[Attempt]

    @property
    def reproducing(self) -> list[Attempt]:
        return [a for a in self.attempts if a.reproduced]

    @property
    def verdicts(self) -> dict[Severity, int]:
        """How many reproducing methods reach each verdict."""
        counts: dict[Severity, int] = {}
        for attempt in self.reproducing:
            assert attempt.impact is not None
            counts[attempt.impact.severity] = counts.get(attempt.impact.severity, 0) + 1
        return counts

    @property
    def verdict(self) -> FingerprintVerdict:
        if self.meta_analysis.reported_estimate is None:
            return FingerprintVerdict.UNANCHORED
        if not self.reproducing:
            return FingerprintVerdict.NOT_REPRODUCED
        if len(self.verdicts) == 1:
            return FingerprintVerdict.ROBUST
        return FingerprintVerdict.METHOD_SENSITIVE

    @property
    def declared(self) -> Attempt:
        return next(a for a in self.attempts if a.method.declared)


def fingerprint(
    ma: MetaAnalysis,
    substantial_threshold: float = SUBSTANTIAL_THRESHOLD,
) -> Fingerprint:
    """Run every candidate method on `ma` and compare the reproducing ones."""
    attempts = []
    for method in candidate_methods(ma):
        try:
            impact = analyse(method.apply(ma), substantial_threshold=substantial_threshold)
        except DataError as exc:
            attempts.append(Attempt(method, error=str(exc)))
            continue
        attempts.append(Attempt(method, impact))
    return Fingerprint(ma, attempts)
