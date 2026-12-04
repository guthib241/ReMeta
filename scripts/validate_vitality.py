#!/usr/bin/env python3
"""Check ReMeta's change flags against VITALITY Study I's 3,902 recalculations.

VITALITY Study I (Xu et al., BMJ 2025;389:e082068) replicated 3,902
meta-analyses that included retracted trials and recalculated each without
them. Its data (CC BY 4.0, see data/validation/README.md) give the pooled
result before and after. This script runs ReMeta's own flag code, the code
behind the "VITALITY criteria" line and the JSON "vitality" object, over
every one, and compares the counts with those the paper publishes.

    python scripts/validate_vitality.py

Standard library and ReMeta only. Run it from a clone, or with ReMeta
installed.
"""

from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from remeta.impact import NO_EVIDENCE, vitality_flags  # noqa: E402
from remeta.stats import PooledResult  # noqa: E402

DATA = ROOT / "data" / "validation" / "vitality-study-1.csv"

#: The counts in the paper: Results, "Overall analyses" (n for each outcome)
#: and "Contaminated evidence in clinical practice guidelines" (218
#: substantially affected meta-analyses from 68 systematic reviews).
PUBLISHED = {
    "direction_changed": 392,
    "significance_changed": 692,
    "both_changed": 218,
    "either_changed": 866,
    "magnitude_changed_over_50pct": 659,
    "substantially_affected": 218,
    "reviews_substantially_affected": 68,
}

#: Measures VITALITY pooled on a ratio scale, whose null is 1.
RATIO_MEASURES = {"RR", "OR", "HR", "IRR", "Ratio of mean"}


def _pooled(estimate: float, low: float, high: float, p: float) -> PooledResult:
    """A pooled result carrying only what the flags read."""
    return PooledResult(estimate, low, high, 0.0, 0.0, p, 0, 0.0, 0.0, 0, 1.0, 0.0, "", {})


def tally(path: Path = DATA, log_scale_magnitude: bool = False) -> dict[str, int]:
    """Count each flag over every analysis in `path`.

    `log_scale_magnitude` measures the magnitude change of a ratio on the
    log scale instead, to show which scale the paper's count implies.
    """
    counts = dict.fromkeys(PUBLISHED, 0)
    counts.update(analyses=0, no_evidence_remains=0)
    reviews: set[str] = set()
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            counts["analyses"] += 1
            measure = row["effectsize"].strip()
            ratio = measure in RATIO_MEASURES
            null = 1.0 if ratio else 0.0
            if int(row["noofretraction"]) >= int(row["noofstudies"]):
                flags = NO_EVIDENCE
            else:
                before = _pooled(*(float(row[k]) for k in ("all_es", "all_lci", "all_uci", "all_p")))
                after = _pooled(*(float(row[k]) for k in
                                  ("exclude_es", "exclude_lci", "exclude_uci", "exclude_p")))
                old, new = before.estimate, after.estimate
                if log_scale_magnitude and ratio and old > 0 and new > 0 and old != 1:
                    change = 100 * (math.log(new) - math.log(old)) / abs(math.log(old))
                else:
                    change = None if old == 0 else 100 * (new - old) / abs(old)
                flags = vitality_flags(before, after, null, change)
            counts["direction_changed"] += flags.direction_changed
            counts["significance_changed"] += flags.significance_changed
            counts["both_changed"] += flags.both_changed
            counts["either_changed"] += flags.direction_changed or flags.significance_changed
            counts["magnitude_changed_over_50pct"] += bool(flags.magnitude_changed_over_50pct)
            counts["substantially_affected"] += flags.substantially_affected
            counts["no_evidence_remains"] += flags.no_evidence_remains
            if flags.substantially_affected:
                reviews.add(row["srfile"])
    counts["reviews_substantially_affected"] = len(reviews)
    return counts


def main() -> int:
    counts = tally()
    n = counts["analyses"]
    print(f"VITALITY Study I: {n} replicated meta-analyses "
          f"({counts['no_evidence_remains']} with every study retracted)\n")
    print(f"{'outcome':34} {'paper':>7} {'ReMeta':>7} {'diff':>6}")
    for name, published in PUBLISHED.items():
        ours = counts[name]
        print(f"{name:34} {published:7d} {ours:7d} {ours - published:+6d}")
    log = tally(log_scale_magnitude=True)["magnitude_changed_over_50pct"]
    print(f"\nmagnitude change on the log scale instead: {log} (paper 659)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
