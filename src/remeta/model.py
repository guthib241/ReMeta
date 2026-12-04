"""Data model for meta-analyses.

A meta-analysis is a set of studies, each contributing an effect estimate and
its variance. ReMeta's job is to recompute the pooled result when one or more
of those studies turns out to be unreliable.

Dependency-free by design: this must run in CI, in a hospital, and on a
librarian's laptop without a scientific Python stack.
"""

from __future__ import annotations

import csv
import json
import math
import re
from dataclasses import MISSING, dataclass, field, fields
from pathlib import Path
from typing import Any, Literal

# Measures on a ratio scale are pooled in log space and reported exponentiated.
# Their null value is 1. Difference measures are pooled directly; null is 0.
RATIO_MEASURES = {"RR", "OR", "HR", "IRR"}
DIFFERENCE_MEASURES = {"MD", "SMD", "RD"}
MEASURES = RATIO_MEASURES | DIFFERENCE_MEASURES

# Measures that can be derived from a 2x2 table of events and participant
# totals. A hazard ratio needs time-to-event data, so it can never be
# reconstructed from counts; supply (yi, vi) for it.
TABLE_MEASURES = {"RR", "OR", "RD"}

# Measures that can be derived from event counts plus person-time at risk.
RATE_MEASURES = {"IRR"}

# Every measure derivable from counts, by either route.
COUNT_MEASURES = TABLE_MEASURES | RATE_MEASURES

MODELS = ("random", "fixed")

#: Between-study variance estimators: DerSimonian-Laird (the default),
#: restricted maximum likelihood, maximum likelihood, Paule-Mandel.
TAU2_METHODS = ("DL", "REML", "ML", "PM")

#: Interval methods: Wald (normal, the default) and Hartung-Knapp-Sidik-Jonkman.
CI_METHODS = ("wald", "hksj")

#: Standardised mean difference conventions: Hedges' g with RevMan 5's
#: approximate small-sample correction (the default), Hedges' g with the exact
#: correction and large-sample variance metafor uses, and uncorrected Cohen's d.
SMD_METHODS = ("revman5", "metafor", "cohen")

#: Measures that group means, standard deviations and sizes can produce.
MEAN_MEASURES = {"MD", "SMD"}

#: How studies are combined: inverse variance (the default), Mantel-Haenszel,
#: or Peto's method, as RevMan names its "statistical method".
POOLING_METHODS = ("IV", "MH", "Peto")

#: Measures Mantel-Haenszel pooling can produce from 2x2 tables.
MH_MEASURES = {"OR", "RR", "RD"}

POOLING_LABEL = {"IV": "inverse-variance", "MH": "Mantel-Haenszel", "Peto": "Peto"}

Measure = Literal["RR", "OR", "HR", "IRR", "MD", "SMD", "RD"]

TABLE_FIELDS = ("events_treat", "total_treat", "events_control", "total_control")
RATE_FIELDS = ("events_treat", "person_time_treat", "events_control", "person_time_control")
INTERVAL_FIELDS = ("estimate", "ci_low", "ci_high")
MEANS_FIELDS = ("mean_treat", "sd_treat", "n_treat", "mean_control", "sd_control", "n_control")


class DataError(ValueError):
    """Raised when input data cannot yield a usable effect estimate.

    The message is written for a researcher rather than a Python developer:
    it names the record at fault and, where possible, how to fix it.
    """


class DoubleZeroError(DataError):
    """Raised for a study with zero cells in both arms of the same column.

    That is no events in either arm, or, the mirror image, the event in every
    participant of both arms. Such a study carries no information about a
    ratio contrast, and its risk difference has a variance of exactly zero,
    so it cannot receive an inverse-variance weight. `pool` catches this,
    drops the study and records the exclusion rather than letting it enter
    the analysis with a continuity-corrected weight it has not earned.
    """


def check_pooling(pooling: str, measure: str, model: str, tau2_method: str, ci_method: str) -> None:
    """Refuse a pooling method combined with choices it does not support.

    Mantel-Haenszel and Peto are implemented as RevMan documents them, and
    RevMan documents no other combinations. Inventing one would produce a
    number no review ever reported.
    """
    if pooling not in POOLING_METHODS:
        raise DataError(
            f"unknown pooling {pooling!r}; use IV (inverse variance), MH "
            f"(Mantel-Haenszel) or Peto"
        )
    if pooling == "IV":
        return
    if pooling == "MH":
        if measure not in MH_MEASURES:
            raise DataError(
                f"Mantel-Haenszel pooling gives an OR, RR or RD from 2x2 tables, "
                f"not a {measure}; use pooling 'IV'"
            )
        if ci_method != "wald":
            raise DataError(
                "the Mantel-Haenszel method uses a Wald interval, so ci_method "
                "must be 'wald'"
            )
        if model == "random" and tau2_method != "DL":
            raise DataError(
                "RevMan's Mantel-Haenszel random-effects method is "
                "DerSimonian-Laird, so tau2_method must be 'DL'"
            )
        return
    if measure != "OR":
        raise DataError(f"Peto's method gives an odds ratio, not a {measure}")
    if model != "fixed":
        raise DataError(
            "Peto's method is a fixed-effect method, so set model to 'fixed'"
        )
    if ci_method != "wald":
        raise DataError("Peto's method uses a Wald interval, so ci_method must be 'wald'")


def _number(value: Any, what: str, *, integral: bool = False) -> float:
    """Coerce a JSON value to a number, or raise a readable DataError."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise DataError(f"{what}: expected a number, got {value!r}")
    if not math.isfinite(value):
        raise DataError(f"{what}: expected a finite number, got {value!r}")
    if integral and float(value) != int(value):
        raise DataError(f"{what}: expected a whole number, got {value!r}")
    return float(value)


@dataclass
class Study:
    """One study contributing to a pooled estimate.

    A study's effect can be given in whichever form the paper prints it:

      - an estimate with its confidence interval, exactly as a forest plot
        shows it ("RR 0.74 [0.56, 0.96]"): estimate, ci_low, ci_high
      - group means, standard deviations and sizes, for MD and SMD
      - a 2x2 table of events and totals, for RR, OR and RD
      - event counts with person-time at risk, for IRR
      - a precomputed effect yi with its variance vi, on the analysis scale

    When a study carries more than one, a precomputed yi/vi wins, then an
    interval, then the raw data: the more processed a number, the closer it
    is to what the review itself pooled.
    """

    id: str
    # Precomputed path: yi is on the analysis scale (log scale for ratios).
    yi: float | None = None
    vi: float | None = None
    # 2x2 path
    events_treat: int | None = None
    total_treat: int | None = None
    events_control: int | None = None
    total_control: int | None = None
    # Rate path: person-time at risk per arm, for incidence rate ratios.
    person_time_treat: float | None = None
    person_time_control: float | None = None
    # Interval path: the effect and its confidence interval as printed, on the
    # reporting scale (the ratio itself for RR, OR, HR and IRR, which ReMeta
    # logs). The variance comes from the interval's width.
    estimate: float | None = None
    ci_low: float | None = None
    ci_high: float | None = None
    ci_level: float = 0.95
    # Means path, for MD and SMD: per-arm mean, standard deviation and size.
    mean_treat: float | None = None
    sd_treat: float | None = None
    n_treat: int | None = None
    mean_control: float | None = None
    sd_control: float | None = None
    n_control: int | None = None
    # Provenance
    doi: str | None = None
    year: int | None = None
    retracted: bool = False
    retraction_reason: str | None = None
    notes: str = ""

    @property
    def has_table(self) -> bool:
        return all(getattr(self, name) is not None for name in TABLE_FIELDS)

    @property
    def has_person_time(self) -> bool:
        """Whether this study supplies event counts with person-time at risk."""
        return all(getattr(self, name) is not None for name in RATE_FIELDS)

    @property
    def has_effect(self) -> bool:
        return self.yi is not None and self.vi is not None

    @property
    def has_interval(self) -> bool:
        """Whether this study supplies an estimate with its confidence interval."""
        return all(getattr(self, name) is not None for name in INTERVAL_FIELDS)

    @property
    def has_means(self) -> bool:
        """Whether this study supplies means, SDs and sizes for both arms."""
        return all(getattr(self, name) is not None for name in MEANS_FIELDS)

    @property
    def is_double_zero(self) -> bool:
        """Whether both arms recorded zero events.

        Only meaningful for a study supplied as counts. A study given as a
        precomputed effect or an interval is never treated as a double zero,
        because the review has already decided how to handle it.
        """
        if self.has_effect or self.has_interval:
            return False
        if not (self.has_table or self.has_person_time):
            return False
        return self.events_treat == 0 and self.events_control == 0

    @property
    def is_all_events(self) -> bool:
        """Whether every participant in both arms had the event.

        The mirror image of a double zero, and excluded for the same reason.
        Only meaningful for a study supplied as a 2x2 table.
        """
        if self.has_effect or self.has_interval or not self.has_table:
            return False
        return (self.events_treat == self.total_treat
                and self.events_control == self.total_control)

    def __post_init__(self) -> None:
        if not self.id or not isinstance(self.id, str):
            raise DataError("every study needs a non-empty string 'id'")

        where = f"study {self.id!r}"
        if self.yi is not None:
            self.yi = _number(self.yi, f"{where}: 'yi'")
        if self.vi is not None:
            self.vi = _number(self.vi, f"{where}: 'vi'")
        for name in TABLE_FIELDS:
            value = getattr(self, name)
            if value is not None:
                setattr(self, name, int(_number(value, f"{where}: {name!r}", integral=True)))
        for name in ("person_time_treat", "person_time_control"):
            value = getattr(self, name)
            if value is not None:
                value = _number(value, f"{where}: {name!r}")
                if value <= 0:
                    raise DataError(
                        f"{where}: {name!r} is person-time at risk and must be "
                        f"positive, got {value}"
                    )
                setattr(self, name, value)

        self._check_interval(where)
        self._check_means(where)

        if not (self.has_table or self.has_effect or self.has_person_time
                or self.has_interval or self.has_means):
            raise DataError(
                f"{where}: needs an estimate with its confidence interval "
                f"({', '.join(INTERVAL_FIELDS)}), group means "
                f"({', '.join(MEANS_FIELDS)}), a 2x2 table "
                f"({', '.join(TABLE_FIELDS)}), event counts with person-time "
                f"({', '.join(RATE_FIELDS)}), or a precomputed effect "
                f"('yi' with 'vi'). " + self._missing_hint()
            )
        if self.has_effect and self.vi is not None and self.vi <= 0:
            raise DataError(
                f"{where}: 'vi' is the variance of the effect and must be "
                f"positive, got {self.vi}"
            )
        if self.has_table:
            for label, total, events in (
                ("treatment", self.total_treat, self.events_treat),
                ("control", self.total_control, self.events_control),
            ):
                assert total is not None and events is not None
                if total <= 0:
                    raise DataError(f"{where}: {label} total must be positive, got {total}")
                if events < 0 or events > total:
                    raise DataError(
                        f"{where}: {label} events ({events}) must be between "
                        f"0 and the {label} total ({total})"
                    )

    def _check_interval(self, where: str) -> None:
        given = [n for n in INTERVAL_FIELDS if getattr(self, n) is not None]
        self.ci_level = _number(self.ci_level, f"{where}: 'ci_level'")
        if not 0 < self.ci_level < 1:
            raise DataError(
                f"{where}: 'ci_level' is the interval's confidence level as a "
                f"proportion, such as 0.95, got {self.ci_level:g}"
            )
        if not given:
            return
        missing = [n for n in INTERVAL_FIELDS if n not in given]
        if missing:
            raise DataError(
                f"{where}: an estimate with its interval needs all of "
                f"{', '.join(INTERVAL_FIELDS)}; add: {', '.join(missing)}"
            )
        for name in INTERVAL_FIELDS:
            setattr(self, name, _number(getattr(self, name), f"{where}: {name!r}"))
        est, low, high = self.estimate, self.ci_low, self.ci_high
        assert est is not None and low is not None and high is not None
        if low > high:
            raise DataError(
                f"{where}: 'ci_low' ({low:g}) is above 'ci_high' ({high:g}); "
                f"are the bounds swapped?"
            )
        if low == high:
            raise DataError(
                f"{where}: the interval [{low:g}, {high:g}] has no width, so "
                f"no variance can be taken from it"
            )
        if not low <= est <= high:
            raise DataError(
                f"{where}: the estimate {est:g} lies outside its own interval "
                f"[{low:g}, {high:g}]; check the row was copied correctly"
            )

    def _check_means(self, where: str) -> None:
        given = [n for n in MEANS_FIELDS if getattr(self, n) is not None]
        if not given:
            return
        missing = [n for n in MEANS_FIELDS if n not in given]
        if missing:
            raise DataError(
                f"{where}: group means need a mean, SD and size for both arms; "
                f"add: {', '.join(missing)}"
            )
        for arm in ("treat", "control"):
            mean, sd, n = f"mean_{arm}", f"sd_{arm}", f"n_{arm}"
            setattr(self, mean, _number(getattr(self, mean), f"{where}: {mean!r}"))
            sd_value = _number(getattr(self, sd), f"{where}: {sd!r}")
            if sd_value <= 0:
                raise DataError(
                    f"{where}: {sd!r} is a standard deviation and must be "
                    f"positive, got {sd_value:g}"
                )
            setattr(self, sd, sd_value)
            n_value = int(_number(getattr(self, n), f"{where}: {n!r}", integral=True))
            if n_value < 2:
                raise DataError(
                    f"{where}: {n!r} is a group size and must be at least 2 "
                    f"for its SD to exist, got {n_value}"
                )
            setattr(self, n, n_value)

    def _missing_hint(self) -> str:
        if self.person_time_treat is not None or self.person_time_control is not None:
            missing = [n for n in RATE_FIELDS if getattr(self, n) is None]
            return f"The rate data is incomplete; add: {', '.join(missing)}."
        given = [n for n in TABLE_FIELDS if getattr(self, n) is not None]
        if given:
            missing = [n for n in TABLE_FIELDS if getattr(self, n) is None]
            return f"The 2x2 table is incomplete; add: {', '.join(missing)}."
        if self.yi is not None:
            return "'yi' was given without 'vi'."
        if self.vi is not None:
            return "'vi' was given without 'yi'."
        return "No effect data was given at all."

    @property
    def se(self) -> float | None:
        """Standard error of the precomputed effect, if there is one."""
        return math.sqrt(self.vi) if self.vi is not None else None


@dataclass
class MetaAnalysis:
    """A pooled analysis, as reported in a published systematic review."""

    id: str
    measure: Measure
    studies: list[Study]
    model: Literal["random", "fixed"] = "random"
    # The review's own method choices, so the gate compares like with like.
    tau2_method: str = "DL"
    ci_method: str = "wald"
    smd_method: str = "revman5"
    pooling: str = "IV"
    # Pool no-event and all-event studies under the continuity correction
    # instead of excluding them, as some software does.
    include_double_zero: bool = False
    title: str = ""
    source_doi: str = ""
    outcome: str = ""
    is_primary_outcome: bool = True
    # True when the studies marked retracted are NOT actually retracted and
    # this analysis is a hypothetical "what if they were removed". Presenting
    # such a removal as a retraction would tell a reader that real trials had
    # been retracted, so ReMeta banners it and cannot be told not to.
    simulated_removal: bool = False
    # What the paper itself reported, for reproduction checks.
    reported_estimate: float | None = None
    reported_ci_low: float | None = None
    reported_ci_high: float | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not self.id or not isinstance(self.id, str):
            raise DataError("every meta-analysis needs a non-empty string 'id'")
        where = f"meta-analysis {self.id!r}"
        if self.measure not in MEASURES:
            raise DataError(
                f"{where}: unknown effect measure {self.measure!r}. "
                f"Supported measures are {', '.join(sorted(MEASURES))}."
            )
        if self.model not in MODELS:
            raise DataError(
                f"{where}: unknown model {self.model!r}. "
                f"Use {' or '.join(repr(m) for m in MODELS)}."
            )
        if self.tau2_method not in TAU2_METHODS:
            raise DataError(
                f"{where}: unknown tau2_method {self.tau2_method!r}. "
                f"Use one of {', '.join(TAU2_METHODS)}."
            )
        if self.ci_method not in CI_METHODS:
            raise DataError(
                f"{where}: unknown ci_method {self.ci_method!r}. "
                f"Use one of {', '.join(CI_METHODS)}."
            )
        if not isinstance(self.include_double_zero, bool):
            raise DataError(
                f"{where}: 'include_double_zero' must be true or false, got "
                f"{self.include_double_zero!r}"
            )
        if self.smd_method not in SMD_METHODS:
            raise DataError(
                f"{where}: unknown smd_method {self.smd_method!r}. "
                f"Use one of {', '.join(SMD_METHODS)}."
            )
        try:
            check_pooling(self.pooling, self.measure, self.model,
                          self.tau2_method, self.ci_method)
        except DataError as exc:
            raise DataError(f"{where}: {exc}") from None
        if len(self.studies) < 2:
            raise DataError(
                f"{where}: pooling needs at least 2 studies, got {len(self.studies)}"
            )
        if self.pooling != "IV":
            for study in self.studies:
                if not study.has_table:
                    raise DataError(
                        f"{where}: {POOLING_LABEL[self.pooling]} pooling works on "
                        f"2x2 tables, and study {study.id!r} has none. Give its "
                        f"counts, or use pooling 'IV' (RevMan's inverse variance)."
                    )
        seen: set[str] = set()
        for study in self.studies:
            if study.id in seen:
                raise DataError(
                    f"{where}: duplicate study id {study.id!r}; study ids must be unique"
                )
            seen.add(study.id)
        if self.reported_estimate is not None:
            self.reported_estimate = _number(
                self.reported_estimate, f"{where}: 'reported_estimate'"
            )

    @property
    def is_ratio(self) -> bool:
        return self.measure in RATIO_MEASURES

    @property
    def null_value(self) -> float:
        """Value indicating no effect, on the reporting scale."""
        return 1.0 if self.is_ratio else 0.0

    @property
    def uses_means(self) -> bool:
        """Whether any study's SMD is computed here from group means."""
        return self.measure == "SMD" and any(
            s.has_means and not s.has_effect and not s.has_interval for s in self.studies
        )

    @property
    def retracted_studies(self) -> list[Study]:
        return [s for s in self.studies if s.retracted]

    @property
    def surviving_studies(self) -> list[Study]:
        return [s for s in self.studies if not s.retracted]


_STUDY_FIELDS = {f.name for f in fields(Study)}
_META_FIELDS = {f.name for f in fields(MetaAnalysis)}


def _unknown_keys(record: dict[str, Any], allowed: set[str], where: str) -> None:
    unknown = sorted(set(record) - allowed)
    if unknown:
        raise DataError(
            f"{where}: unrecognised field(s) {', '.join(repr(k) for k in unknown)}. "
            f"Allowed fields are {', '.join(sorted(allowed))}."
        )


def from_dict(record: dict[str, Any]) -> MetaAnalysis:
    """Build a MetaAnalysis from a plain dictionary (e.g. parsed JSON).

    The input dictionary is not modified.
    """
    if not isinstance(record, dict):
        raise DataError(
            f"expected a JSON object describing a meta-analysis, got {type(record).__name__}"
        )
    fields_given = dict(record)
    raw_studies = fields_given.pop("studies", None)
    if raw_studies is None:
        raise DataError(
            f"meta-analysis {fields_given.get('id', '<no id>')!r}: missing 'studies'"
        )
    if not isinstance(raw_studies, list):
        raise DataError("'studies' must be a list of study objects")

    where = f"meta-analysis {fields_given.get('id', '<no id>')!r}"
    _unknown_keys(fields_given, _META_FIELDS - {"studies"}, where)
    for required in ("id", "measure"):
        if required not in fields_given:
            raise DataError(f"{where}: missing required field {required!r}")

    studies = []
    for index, raw in enumerate(raw_studies):
        if not isinstance(raw, dict):
            raise DataError(f"{where}: study #{index + 1} must be a JSON object")
        _unknown_keys(raw, _STUDY_FIELDS, f"{where}: study #{index + 1}")
        if "id" not in raw:
            raise DataError(f"{where}: study #{index + 1} is missing required field 'id'")
        studies.append(Study(**raw))

    return MetaAnalysis(studies=studies, **fields_given)


def _read_text(path: Path, kind: str) -> str:
    try:
        # utf-8-sig also accepts the byte-order mark Excel writes.
        return path.read_text(encoding="utf-8-sig")
    except FileNotFoundError:
        raise DataError(f"no such file: {path}") from None
    except IsADirectoryError:
        raise DataError(f"{path} is a directory, not a {kind} file") from None
    except UnicodeDecodeError:
        raise DataError(f"{path} is not UTF-8 text; is it really a {kind} file?") from None
    except OSError as exc:
        raise DataError(f"could not read {path}: {exc.strerror or exc}") from None


def to_dict(ma: MetaAnalysis) -> dict[str, Any]:
    """`ma` as a plain dictionary that from_dict reads back unchanged.

    Fields left at their defaults are omitted, so a saved file stays as
    short as the one it came from.
    """

    def compact(obj: Any, skip: set[str]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for f in fields(obj):
            if f.name in skip:
                continue
            value = getattr(obj, f.name)
            if f.default is not MISSING and value == f.default:
                continue
            if f.default_factory is not MISSING and value == f.default_factory():
                continue
            out[f.name] = value
        return out

    record = compact(ma, {"studies"})
    record["studies"] = [compact(s, set()) for s in ma.studies]
    return record


def load(path: str | Path) -> list[MetaAnalysis]:
    """Load meta-analyses from a JSON file, or one analysis from a CSV/TSV file.

    A JSON file holds a single analysis object or a list of them. A file
    ending in .csv or .tsv holds one analysis in the spreadsheet layout
    described in load_csv. Raises DataError with a researcher-readable
    message if the file is missing, malformed, or does not describe a usable
    analysis.
    """
    path = Path(path)
    if path.suffix.lower() in (".csv", ".tsv"):
        return [load_csv(path)]
    text = _read_text(path, "JSON")

    try:
        raw = json.loads(text)
    except json.JSONDecodeError as exc:
        raise DataError(
            f"{path} is not valid JSON: {exc.msg} (line {exc.lineno}, column {exc.colno})"
        ) from None

    records = raw if isinstance(raw, list) else [raw]
    if not records:
        raise DataError(f"{path} contains an empty list; expected at least one meta-analysis")
    return [from_dict(record) for record in records]


# --------------------------------------------------------------------------
# CSV / TSV
# --------------------------------------------------------------------------

#: Study columns read as text; every other study column is a number, except
#: the true/false ones.
_TEXT_STUDY_FIELDS = {"id", "doi", "retraction_reason", "notes"}
_BOOL_STUDY_FIELDS = {"retracted"}
_TEXT_SETTINGS = {
    "id", "measure", "model", "pooling", "tau2_method", "ci_method",
    "smd_method", "title", "outcome", "source_doi",
}
_BOOL_SETTINGS = {"include_double_zero", "simulated_removal", "is_primary_outcome"}
_NUMBER_SETTINGS = {"reported_estimate", "reported_ci_low", "reported_ci_high"}
_SETTINGS = _TEXT_SETTINGS | _BOOL_SETTINGS | _NUMBER_SETTINGS

_TRUE = {"true", "yes", "y", "1"}
_FALSE = {"false", "no", "n", "0"}

_SETTING_LINE = re.compile(r"^#\s*([A-Za-z_][A-Za-z0-9_]*)\s*:\s*(.*?)\s*$")


def _boolean(text: str, where: str) -> bool:
    lowered = text.strip().lower()
    if lowered in _TRUE:
        return True
    if lowered in _FALSE:
        return False
    raise DataError(f"{where}: expected true or false, got {text!r}")


def _cell_number(text: str, where: str) -> int | float:
    cleaned = text.strip()
    try:
        return int(cleaned)
    except ValueError:
        pass
    try:
        return float(cleaned)
    except ValueError:
        pass
    hint = ""
    if re.fullmatch(r"-?\d+,\d+", cleaned):
        hint = (". ReMeta reads numbers with a decimal point; if your "
                "spreadsheet writes decimal commas, export it with points")
    raise DataError(f"{where}: expected a number, got {text!r}{hint}")


def _delimiter(header: str, path: Path) -> str:
    if path.suffix.lower() == ".tsv":
        return "\t"
    counts = {d: header.count(d) for d in (",", ";", "\t")}
    best = max(counts, key=lambda d: counts[d])
    return best if counts[best] else ","


def load_csv(path: str | Path) -> MetaAnalysis:
    """Load one meta-analysis from a spreadsheet-style CSV or TSV file.

    The layout:

        ## Free-text comment lines start with two hashes.
        # id: my-review-outcome-1
        # measure: RR
        # reported_estimate: 0.74
        id,events_treat,total_treat,events_control,total_control,retracted
        Smith 2011,4,123,11,139,false
        Jones 2014,6,306,29,303,true

    Lines of the form "# key: value" set analysis fields, and an unknown key
    is an error, as in JSON; any other line starting with "#" is a comment.
    The first other line is the header, naming study fields; each line after
    it is one study. An empty cell leaves that field out, so different rows
    can supply different kinds of input. The delimiter is a tab for .tsv, and
    otherwise whichever of comma, semicolon or tab the header uses.
    """
    path = Path(path)
    text = _read_text(path, "CSV")
    record: dict[str, Any] = {}
    data_lines: list[tuple[int, str]] = []
    for number, line in enumerate(text.splitlines(), start=1):
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith("##"):
            continue
        if stripped.startswith("#"):
            match = _SETTING_LINE.match(stripped)
            if match is None:
                continue
            key, value = match.groups()
            where = f"{path.name}, line {number}"
            if key not in _SETTINGS:
                raise DataError(
                    f"{where}: unrecognised setting {key!r}. Settings are "
                    f"{', '.join(sorted(_SETTINGS))}. Start a free-text comment "
                    f"line with '##' instead."
                )
            if value == "":
                continue
            if key in _BOOL_SETTINGS:
                record[key] = _boolean(value, f"{where}, setting {key!r}")
            elif key in _NUMBER_SETTINGS:
                record[key] = float(_cell_number(value, f"{where}, setting {key!r}"))
            else:
                record[key] = value
            continue
        data_lines.append((number, line))

    if not data_lines:
        raise DataError(
            f"{path.name}: no header row and no studies; after the settings, "
            f"add a header row of study fields and one row per study"
        )
    header_number, header_line = data_lines[0]
    delimiter = _delimiter(header_line, path)
    header = [h.strip() for h in next(csv.reader([header_line], delimiter=delimiter))]
    unknown = [h for h in header if h not in _STUDY_FIELDS]
    if unknown:
        raise DataError(
            f"{path.name}, line {header_number}: unrecognised column(s) "
            f"{', '.join(repr(h) for h in unknown)}. Allowed columns are "
            f"{', '.join(sorted(_STUDY_FIELDS))}."
        )
    duplicated = sorted({h for h in header if header.count(h) > 1})
    if duplicated:
        raise DataError(
            f"{path.name}, line {header_number}: column(s) "
            f"{', '.join(repr(h) for h in duplicated)} appear more than once"
        )
    if "id" not in header:
        raise DataError(f"{path.name}, line {header_number}: the header needs an 'id' column")

    studies: list[dict[str, Any]] = []
    for number, line in data_lines[1:]:
        cells = next(csv.reader([line], delimiter=delimiter))
        where = f"{path.name}, line {number}"
        if len(cells) != len(header):
            raise DataError(
                f"{where}: {len(cells)} cells for {len(header)} columns; check "
                f"for a stray or missing delimiter"
            )
        study: dict[str, Any] = {}
        for column, cell in zip(header, cells):
            if cell.strip() == "":
                continue
            at = f"{where}, column {column!r}"
            if column in _TEXT_STUDY_FIELDS:
                study[column] = cell.strip()
            elif column in _BOOL_STUDY_FIELDS:
                study[column] = _boolean(cell, at)
            else:
                study[column] = _cell_number(cell, at)
        if "id" not in study:
            raise DataError(f"{where}: every study needs an id")
        studies.append(study)

    if not studies:
        raise DataError(f"{path.name}: the header has no study rows under it")
    record["studies"] = studies
    return from_dict(record)
