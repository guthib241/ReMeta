# Changelog

All notable changes to ReMeta. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/). Before 1.0, a minor version may
change the public API; every such change is listed here.

## [Unreleased]

### Added

- **Validation against VITALITY Study I's data.** Its 3,902 published
  before-and-after recalculations (CC BY 4.0) are in
  `data/validation/vitality-study-1.csv`, and
  `scripts/validate_vitality.py` runs ReMeta's flag code over them. Every
  count is within 16 analyses of the paper's.
- **`remeta retractions`**: looks up each study's DOI in Crossref, reports
  retraction notices (from publishers and from Retraction Watch),
  expressions of concern and corrections, compares them with the file's
  `retracted` flags, and with `--write` saves a marked copy. The only
  command that uses the network.
- `remeta.model.to_dict`, the inverse of `from_dict`.

### Changed

- The all-retracted special case now counts as a magnitude change in the
  VITALITY flags (`magnitude_changed_over_50pct` is true, not null). The
  paper's published count requires it.

## [0.2.0] - 2026-11-13

### Added

- **Methods reviews actually used**, declared on the analysis and never
  substituted silently: REML, ML and Paule-Mandel τ² beside DerSimonian-Laird
  (`tau2_method`); Hartung-Knapp-Sidik-Jonkman intervals (`ci_method`);
  prediction intervals for random effects; Mantel-Haenszel pooling for OR, RR
  and RD, fixed and RevMan's "M-H, Random", and Peto's odds ratio
  (`pooling`), all following Cochrane's *Statistical algorithms in Review
  Manager*.
- **Studies as papers print them**: an estimate with its confidence interval
  (`estimate`, `ci_low`, `ci_high`, `ci_level`), and group means, SDs and sizes
  for MD and SMD (`smd_method`: `revman5`, `metafor` or `cohen`). A printed
  estimate off-centre in its own interval by more than rounding explains is
  flagged as a warning.
- **`remeta fingerprint`**: runs every method the data allow, keeps those that
  reproduce the published result, and reports whether they agree on the
  verdict (`ROBUST`, `METHOD-SENSITIVE`, `NOT REPRODUCED`, `UNANCHORED`).
- **VITALITY Study I outcome flags** on every recalculation, in the report and
  as a `vitality` object in the JSON.
- **CSV and TSV input**, laid out as a spreadsheet, and **`remeta template`** to
  print a starter file for any measure and kind of input.
- **`remeta check --html`**: a self-contained HTML report with a forest plot
  per analysis, light and dark themes, and a table view of every number.
- `include_double_zero` can be declared on an analysis.
- A worked example whose verdict depends on the method,
  `data/examples/example-method-sensitive.json`.
- Validation against independent implementations, frozen as fixtures so the
  package stays standard-library only: scipy for the distributions,
  statsmodels and direct likelihood maximisation for τ², statsmodels for
  Mantel-Haenszel and the RevMan SMD, Stata's `metan` for Mantel-Haenszel and
  Peto on the BCG trials.
- Every README output block marked as coming from a command is checked
  against the live command in the test suite.
- `CITATION.cff`, `SECURITY.md`, issue templates, and this changelog.
- `py.typed`, so type checkers use the package's annotations.

### Changed

- The gate's absolute tolerance (0.01 per value, 0.03 together) is now
  verified as VITALITY Study I's replication rule, quoted from the paper's
  Methods; it was previously recorded as unverified.
- JSON output gains `pooling`, `tau2_method`, `ci_method`, `t_df`, `pi_low`,
  `pi_high`, `warnings` and `excluded` on each pooled result, and
  `smd_method` and `vitality` on each analysis.
- The text report names the full method on its `Model` line and shows a
  prediction interval.
- An interval with a negative bound prints as `-0.62 to -0.12`, not
  `-0.62–-0.12`.
- `pool_meta(ma, include_double_zero=None)` now defaults to the analysis's own
  setting.

### Fixed

- A study in which every participant in both arms had the event was
  continuity-corrected and pooled. For a risk ratio its corrected variance is
  tiny, and in a test case it took 99.6% of the pooled weight; a risk
  difference analysis containing one stopped with an error. Such studies are
  now excluded with the reason recorded, as RevMan and metafor do.
- A risk difference with no events in one arm and events in everyone in the
  other stopped the analysis. It now takes RevMan's 0.5 correction.
- The README said every zero cell gets the 0.5 correction; that was never
  true for risk differences.

## [0.1.0] - 2026-09-10

### Added

- First release: reproduce a published pooled estimate from study-level data,
  remove retracted studies, recalculate, and classify the change; the
  reproduction gate; `remeta check` and `remeta fragility`; JSON output;
  DerSimonian-Laird and inverse-variance pooling validated against the BCG
  trials.

[0.2.0]: https://github.com/guthib241/ReMeta/compare/3239776...6ff5e64
[0.1.0]: https://github.com/guthib241/ReMeta/tree/3239776
