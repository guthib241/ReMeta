# ReMeta

**Reassess meta-analysis results after study retractions.**

[![CI](https://github.com/guthib241/ReMeta/actions/workflows/ci.yml/badge.svg)](https://github.com/guthib241/ReMeta/actions/workflows/ci.yml)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue)](pyproject.toml)
[![Dependencies: none](https://img.shields.io/badge/dependencies-none-lightgrey)](pyproject.toml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue)](LICENSE)

A study in a systematic review gets retracted. ReMeta takes the review's
study-level data, removes the retracted study, recalculates the pooled
estimate, and tells you whether the conclusion actually changed.

```text
ReMeta 0.2.0
──────────────────────────────────────────────────────────

GATE: REPRODUCED — reproduces the published estimate and interval (absolute rule)
    estimate  published 0.7400     computed 0.7351     difference -0.00491   tolerance 0.01
    ci_low    published 0.5600     computed 0.5629     difference +0.00288   tolerance 0.01
    ci_high   published 0.9600     computed 0.9600     difference -0.00002   tolerance 0.01

Analysis: example-significance-loss
Title:    Worked example: retraction removes statistical significance
Outcome:  Synthetic outcome
Measure:  RR
Model:    random-effects (DerSimonian-Laird, Wald CI)
Studies:  4 (1 retracted)

Original
  RR      0.74
  95% CI  0.56–0.96
  95% PI  0.24–2.22
  p       0.024
  4 studies, I² 65%, τ² 0.047

After removing retracted studies
  RR      0.84
  95% CI  0.68–1.04
  95% PI  0.22–3.30
  p       0.112
  3 studies, I² 0%, τ² 0.000

Impact
  SIGNIFICANCE CHANGED
  Change in estimate: +14.7%
  Retracted weight:   32.3%
  Removed:            Fabricated 2015
  VITALITY criteria:  significance changed

Action: human review recommended

──────────────────────────────────────────────────────────
1 analysis checked · 1 needs human review
```

## Why ReMeta?

When a study included in a systematic review or meta-analysis is later
retracted, the important question is not simply whether the paper was
retracted — it is whether removing that study changes the review's conclusion.

Those are different questions, and only the second one matters for practice.
Some retractions barely move the pooled estimate. Others flip its direction.
Existing tools tell you that a review cites retracted work; they do not tell
you whether the review's answer survives without it.

That question has been asked at scale, and the answer is not reassuring. In a
retrospective cohort of 3,902 meta-analyses that included retracted trials,
removing those trials changed the direction of the pooled effect in 8.4% of
them, its statistical significance in 16.0%, both in 3.9%, and the size of
the effect by more than 50% in 15.7%
([Xu et al., *BMJ*, 2025](https://doi.org/10.1136/bmj-2024-082068)).
A separate hand recalculation of 166 meta-analyses in high-impact journals
found the effect estimate moved by at least 10% in 42% of primary outcomes,
while 96% of recalculated estimates still fell inside the original confidence
interval ([Graña Possamai et al., *JAMA Internal Medicine*,
2025](https://doi.org/10.1001/jamainternmed.2025.0256)).

So most retractions are survivable and some are not, and the only way to know
which is to redo the arithmetic. ReMeta redoes the arithmetic.

## What it does

Given a meta-analysis and which of its studies are retracted, ReMeta:

1. **reproduces** the original pooled estimate from the study-level data,
2. **removes** the studies marked as retracted,
3. **recalculates** the pooled estimate, confidence interval and p-value,
4. **compares** the two results,
5. **classifies** the impact on a published set of thresholds,
6. **highlights** the cases that need human review.

This is a reproducible recalculation, not an AI opinion. You supply the
study-level data; ReMeta runs closed-form, deterministic statistics on it.
Anyone with the same numbers gets the same answer, by hand if they like.

Step 1 is a gate, not a formality, and it is enforced in code. Before forming
any verdict, ReMeta recomputes the estimate and confidence interval the
review itself printed. If it cannot reproduce them, **no verdict is issued at
all**: the result is `UNVERIFIED`, nothing is compared, and the command exits
`3`. A recalculation you cannot anchor to the published result is a different
analysis wearing the same name.

That is a verification problem in the input data, not a finding about the
review. See [The reproduction gate](#the-reproduction-gate).

## Quick start

```bash
git clone https://github.com/guthib241/ReMeta.git
cd ReMeta

python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .

remeta --help
remeta check data/examples/example-significance-loss.json

# Then start your own analysis from a template:
remeta template --csv --output my-review.csv
```

On Windows, activate the virtual environment with:

```powershell
.venv\Scripts\activate
```

## Installation

ReMeta needs **Python 3.10 or newer** and nothing else. It has no
dependencies: the normal, chi-square and Student-t distributions are
implemented directly, so it runs on a locked-down laptop and in CI without a
scientific Python stack.

Install from a clone, as above, or straight from GitHub:

```bash
python -m pip install "git+https://github.com/guthib241/ReMeta.git"
```

Both give you the `remeta` command. `python -m remeta` works identically and
is handy when the script directory is not on your `PATH`:

```bash
python -m remeta check data/examples/example-significance-loss.json
```

To run ReMeta from a clone without installing anything at all:

```bash
PYTHONPATH=src python3 -m remeta check data/examples/example-significance-loss.json
```

## Your first analysis

The repository ships five input files you can run immediately.

```bash
remeta check data/examples/example-significance-loss.json
```

That produces the report at the top of this page. Reading it:

| Line | Meaning |
| --- | --- |
| `GATE` | Whether ReMeta reproduced what the review printed. Nothing below it means anything if this line says `FAILED`. |
| `Original` | The pooled estimate with all studies included, including the retracted one. |
| `After removing…` | The same calculation over the surviving studies only. |
| `Change in estimate` | Percentage move in the point estimate, on the reporting scale. |
| `Retracted weight` | Share of the original pooled weight the retracted studies carried. |
| `Impact` | The severity class (see below). |
| `Action` | Whether a human needs to look at this. |

Every published number the gate checked is shown against the one ReMeta
computed, at full precision, because rounding is exactly what the gate
adjudicates.

In this example a significant risk ratio of 0.74 (p = 0.024) becomes 0.84
(p = 0.112) once the fabricated trial is removed. The direction is unchanged
and the estimate only moves 14.7%, but the result crosses the conventional
significance boundary, so the review's claim no longer holds as stated.

The others:

```bash
# The pooled effect crosses the null: the review's direction was wrong.
remeta check data/examples/example-direction-reversal.json

# The gate fires and ReMeta refuses to issue a verdict. Exits 3.
remeta check data/examples/example-unverified.json

# Two methods reproduce the published numbers and disagree. Exits 1.
remeta fingerprint data/examples/example-method-sensitive.json

# A real published meta-analysis with no retractions, used to validate the maths.
remeta check data/bcg_colditz_1994.json
```

The example files under `data/examples/` are **synthetic**, built to
demonstrate each outcome. `data/bcg_colditz_1994.json` is real published
trial data.

To start your own, print a template, fill in your studies, and check it:

```bash
remeta template --csv --output my-review.csv          # counts, for a risk ratio
remeta template --measure SMD --csv --output my.csv   # group means
remeta template --measure HR                          # JSON, from printed intervals
remeta check my-review.csv
```

## The reproduction gate

Every analysis is checked against what the review printed before anything is
compared. The gate has four outcomes:

| State | Meaning | Verdict issued |
| --- | --- | --- |
| `REPRODUCED` | The estimate and both interval bounds match within tolerance. | yes |
| `PARTIAL` | Everything reported matches, but the interval was not reported, so the check is weaker. | yes, labelled |
| `FAILED` | Something reported falls outside tolerance. | **no** |
| `UNANCHORED` | The input declared nothing to compare against. | yes, labelled, and always ranked below anchored results |

Two tolerance rules are tried, and a pass under either is a pass. The report
records which one granted it.

| Rule | Tolerance |
| --- | --- |
| `absolute` | 0.01 on each compared value, or 0.03 across all of them. This is VITALITY Study I's published replication tolerance. |
| `precision` | Half a unit in the last digit each value was printed to, so 0.49 allows 0.005 |

A `FAILED` gate is the one case where ReMeta refuses to answer the question
you asked it. That is deliberate. Try it:

```bash
remeta check data/examples/example-unverified.json    # exits 3
```

<!-- output: check data/examples/example-unverified.json -->
```text
GATE: FAILED — cannot reproduce the published result; no verdict is issued
  ! estimate  published 0.3000     computed 0.7351     difference +0.43509   tolerance 0.01
  ! ci_low    published 0.1800     computed 0.5629     difference +0.38288   tolerance 0.01
  ! ci_high   published 0.5000     computed 0.9600     difference +0.45998   tolerance 0.01
```

When this happens, the input rows do not produce the published result. The
usual causes are an extraction error, a different pooling method, or a
different set of included studies. All of them are things to investigate in
the data, and none of them is a conclusion about the review. When the method
is the suspect, `remeta fingerprint` tries them all (below).

## Method fingerprint

A methods section often does not say which τ² estimator, interval or pooling
method produced the forest plot, and programs default differently. Rounded
to two decimals, several methods can reproduce the same published numbers.
That matters only if they disagree about the retraction, so the fingerprint
asks exactly that: it runs every method ReMeta implements that the data
allow, keeps the ones that pass the reproduction gate, and compares their
verdicts.

```bash
remeta fingerprint data/examples/example-method-sensitive.json    # exits 1
```

<!-- output: fingerprint data/examples/example-method-sensitive.json -->
```text
Analysis:   example-method-sensitive
Published:  RR 0.74 (0.56–0.97)

  ✗  fixed · inverse variance                    0.82 (0.71–0.94)    not reproduced
  ✓  random · DerSimonian-Laird · Wald           0.74 (0.56–0.97)    SIGNIFICANCE CHANGED  · declared
  ✓  random · DerSimonian-Laird · Hartung-Knapp  0.74 (0.56–0.97)    SIGNIFICANCE CHANGED
  ✓  random · REML · Wald                        0.74 (0.57–0.96)    MINIMAL SHIFT
  ✓  random · REML · Hartung-Knapp               0.74 (0.56–0.98)    SIGNIFICANCE CHANGED
  ✗  random · ML · Wald                          0.75 (0.59–0.95)    not reproduced
  ✗  random · ML · Hartung-Knapp                 0.75 (0.57–0.99)    not reproduced
  ✗  random · Paule-Mandel · Wald                0.76 (0.61–0.94)    not reproduced
  ✗  random · Paule-Mandel · Hartung-Knapp       0.76 (0.57–1.01)    not reproduced

Reproduced by 4 of 9 methods, which disagree: 3 SIGNIFICANCE CHANGED, 1 MINIMAL SHIFT.
Fingerprint: METHOD-SENSITIVE — the published numbers cannot tell these
  methods apart, and they reach different verdicts; check the review's methods
  section and declare the method it used.
```

Here the published interval cannot tell DerSimonian-Laird from REML, and the
two disagree about whether removing the retracted trial changes significance.
A reader should find out from the review which one it used, and declare it,
before trusting either verdict.

| Fingerprint | Meaning | Exit |
| --- | --- | --- |
| `ROBUST` | Every method that reproduces the published result reaches the same verdict. | `0` |
| `METHOD-SENSITIVE` | Reproducing methods disagree, so the verdict hinges on a choice the published numbers cannot settle. | `1` |
| `NOT REPRODUCED` | No method reproduces the published result. Check the input. | `3` |
| `UNANCHORED` | Nothing published to compare against. | `3` |

The candidates are inverse variance with a fixed effect and with random
effects under each τ² estimator and interval method; Mantel-Haenszel and Peto
when every study is a 2×2 table; each SMD convention when the SMD comes from
group means; and the inclusion of no-event studies when there are any. A
seeded test publishes 150 synthetic analyses to two decimals under a random
true method and checks the fingerprint recovers that method every time.

## Finding the retractions

ReMeta trusts the `retracted` flags you give it, so it can also check them.
Give each study its `doi`, and:

```bash
remeta retractions my-review.json
remeta retractions my-review.json --write my-review-marked.json
```

For every DOI, ReMeta asks Crossref, whose metadata records retraction
notices against the retracted work, from publishers and from the Retraction
Watch database. It reports each retraction with its notice and date, flags an
expression of concern for a person to judge, and lists corrections without
treating them as retractions. It exits `1` when Crossref records a retraction
the file does not mark, `0` when the file agrees, and `3` when a DOI could not
be checked. `--write` saves a copy with those retractions marked and the
notice recorded as the reason; it never unmarks a study and never overwrites
a file.

This is the only command that uses the network. It sends each DOI to
`api.crossref.org` and nothing else; pass `--mailto` with an address only if
you want Crossref to be able to contact you, as it asks of regular users. A
DOI Crossref has no notice for is not proof that a study stands: retractions
can take time to appear.

## Simulated removal

Removing studies that are **not** retracted, to ask what would happen if they
were, is a legitimate thing to want. Presenting it as a retraction impact is
not: a reader who sees real trials listed under "removed" will conclude those
trials were retracted.

Set `"simulated_removal": true` on the analysis and ReMeta prints a banner
above every result, in text and in JSON. There is no flag to suppress it, and
a test asserts there never will be.

```text
SIMULATED REMOVAL — the studies removed below are NOT retracted. This is a
hypothetical recalculation, not a retraction impact.
```

## Input format

One JSON object per meta-analysis, or a JSON array of them. Each study
gives its effect in whichever form the paper prints it: the estimate with its
confidence interval exactly as the forest plot shows it, group means and
standard deviations, a 2×2 table of counts, events with person-time, or a
precomputed effect with its variance.

```json
{
  "id": "example-2024",
  "measure": "RR",
  "model": "random",
  "title": "Drug X for condition Y",
  "outcome": "All-cause mortality",
  "reported_estimate": 0.49,
  "studies": [
    {
      "id": "Smith 2011",
      "events_treat": 4,
      "total_treat": 123,
      "events_control": 11,
      "total_control": 139
    },
    {
      "id": "Lee 2016",
      "estimate": 0.62,
      "ci_low": 0.41,
      "ci_high": 0.94
    },
    {
      "id": "Jones 2014",
      "yi": -0.51,
      "vi": 0.043,
      "retracted": true,
      "retraction_reason": "Data fabrication"
    }
  ]
}
```

**Analysis fields**

| Field | Required | Meaning |
| --- | --- | --- |
| `id` | yes | Unique identifier for this analysis. |
| `measure` | yes | Effect measure (see below). |
| `studies` | yes | At least two studies. |
| `model` | no | `random` (default) or `fixed`. |
| `pooling` | no | `IV` (default), `MH` Mantel-Haenszel or `Peto`, as the forest plot's heading says. See below. |
| `tau2_method`, `ci_method` | no | The review's heterogeneity estimator and interval method. See below. |
| `smd_method` | no | The standardised mean difference convention, for studies given as means. See below. |
| `title`, `outcome` | no | Free text, shown in the report. |
| `source_doi`, `is_primary_outcome` | no | Provenance. |
| `reported_estimate` | no | What the paper printed, for the reproduction gate. |
| `reported_ci_low`, `reported_ci_high` | no | The published interval. Supply both to get the strongest gate check. |
| `simulated_removal` | no | `true` when the removed studies are not actually retracted. |
| `metadata` | no | Any object; ReMeta stores it and does not interpret it. |

**Study fields**

| Field | Meaning |
| --- | --- |
| `id` | Unique within the analysis. |
| `estimate`, `ci_low`, `ci_high` | The effect and its confidence interval as printed, on the **reporting scale**: the ratio itself for RR, OR, HR and IRR. All three or none. |
| `ci_level` | That interval's confidence level, as a proportion. Defaults to `0.95`. |
| `mean_treat`, `sd_treat`, `n_treat`, `mean_control`, `sd_control`, `n_control` | Group means, standard deviations and sizes, for `MD` and `SMD`. All six or none. |
| `events_treat`, `total_treat`, `events_control`, `total_control` | The 2×2 table. All four or none. |
| `events_treat`, `person_time_treat`, `events_control`, `person_time_control` | Event counts with person-time at risk, for incidence rate ratios. |
| `yi`, `vi` | Precomputed effect and its variance. `yi` is on the **log scale** for ratio measures. Both or neither. |
| `retracted` | `true` to exclude this study from the recalculation. Defaults to `false`. |
| `retraction_reason`, `doi`, `year`, `notes` | Provenance. |

If a study gives more than one form, a precomputed `yi`/`vi` wins, then an
estimate with its interval, then the raw data: the more processed a number,
the closer it is to what the review itself pooled. A study can use any form,
and one analysis can mix them. Unrecognised fields are rejected rather than
ignored, so a typo in a key is an error you can see instead of a silently
dropped retraction flag.

An estimate with its interval becomes a variance through the interval's
width: a Wald interval is the estimate ± z × SE, on the log scale for ratios.
That interval is symmetric about its estimate, so a printed row whose
estimate sits off-centre by more than rounding to its printed digits can
explain was probably mistyped, or comes from an exact or profile-likelihood
interval, for which the variance is only approximate. ReMeta still pools it,
and lists a warning in the report and the JSON for you to check.

### Spreadsheets (CSV)

A file ending in `.csv` (or `.tsv`) holds one analysis the way a spreadsheet
does: settings on lines of the form `# key: value`, then a header row of the
study fields above, then one row per study. `remeta template --csv` prints
this one:

<!-- output: template --csv -->
```text
## ReMeta input: one meta-analysis.
## Lines '# key: value' are settings; lines starting '##' are comments.
## Replace the example studies with yours, one per row, and mark each
## retracted study true. Copy the pooled result the review printed into the
## reported_ fields: ReMeta checks it reproduces that result before
## comparing anything. See the README for every field.
# id: my-review-outcome-1
# measure: RR
# model: random
# reported_estimate:
# reported_ci_low:
# reported_ci_high:
id,events_treat,total_treat,events_control,total_control,retracted,retraction_reason
Study A 2011,12,100,20,100,false,
Study B 2014,8,120,15,118,true,Data fabrication
Study C 2018,30,250,41,245,false,
```

An empty cell leaves that field out, so rows can supply different kinds of
input. `retracted` accepts `true`/`false`, `yes`/`no` or `1`/`0`. Lines
starting with `##` are comments. As with JSON, an unknown column or setting
is an error rather than something quietly ignored, and a cell that is not a
number names its line and column. Numbers need a decimal point: a decimal
comma is refused with a hint rather than guessed at.

## Supported measures and models

| Measure | From raw data | From estimate + CI | From `yi`/`vi` | Null |
| --- | --- | --- | --- | --- |
| `RR` risk ratio | 2×2 table | yes | yes | 1 |
| `OR` odds ratio | 2×2 table | yes | yes | 1 |
| `RD` risk difference | 2×2 table | yes | yes | 0 |
| `IRR` incidence rate ratio | events + person-time | yes | yes | 1 |
| `HR` hazard ratio | no | yes | yes | 1 |
| `MD` mean difference | means, SDs, sizes | yes | yes | 0 |
| `SMD` standardised mean difference | means, SDs, sizes | yes | yes | 0 |

Ratio measures are pooled in log space and reported exponentiated.

An incidence rate ratio is a ratio of *rates*, so it needs person-time at
risk in each arm, not participant totals. A hazard ratio needs time-to-event
data and cannot be reconstructed from counts at all; give the published
hazard ratio with its interval instead. ReMeta refuses both rather than
quietly computing a different quantity under the label you asked for, and
says which fields to supply instead.

A mean difference from group means is m₁ − m₂ with variance
sd₁²/n₁ + sd₂²/n₂. A standardised mean difference divides by the pooled
within-group SD, and reviews have used three conventions for it, so declare
the one the review used as `smd_method`:

| `smd_method` | Effect | Variance | Used by |
| --- | --- | --- | --- |
| `revman5` (default) | Hedges' g, J = 1 − 3/(4N − 9) | N/(n₁n₂) + g²/(2(N − 3.94)) | RevMan 5 |
| `metafor` | Hedges' g, exact gamma-function J | 1/n₁ + 1/n₂ + g²/(2N) | metafor's `escalc(measure = "SMD")` |
| `cohen` | Cohen's d, no correction | N/(n₁n₂) + d²/(2N) | Borenstein et al. 2009 |

N is n₁ + n₂. All three are checked against independent computations in
statsmodels and scipy (see [Validation](#validation)).

Declare the model the review used, and ReMeta reproduces it:

| Field | Options | Default |
| --- | --- | --- |
| `model` | `random`, `fixed` | `random` |
| `pooling` | `IV` inverse variance, `MH` Mantel-Haenszel, `Peto` | `IV` |
| `tau2_method` | `DL` DerSimonian-Laird, `REML`, `ML`, `PM` Paule-Mandel | `DL` |
| `ci_method` | `wald`, `hksj` Hartung-Knapp-Sidik-Jonkman | `wald` |

The defaults are the conventional choices most published reviews used, and
they never change silently. The alternatives exist because reviews used them:
RevMan made REML its default for new random-effects analyses in 2024, and
metafor has always defaulted to it.

A Cochrane forest plot names its method in the heading, such as
"M-H, Random, 95% CI". `pooling` reproduces the three RevMan offers for 2×2
tables, using the formulas in Cochrane's *Statistical algorithms in Review
Manager*:

| Heading | Declare | Measures |
| --- | --- | --- |
| IV, Fixed / IV, Random | `"pooling": "IV"` with `model` | all |
| M-H, Fixed | `"pooling": "MH", "model": "fixed"` | `OR`, `RR`, `RD` |
| M-H, Random | `"pooling": "MH", "model": "random"` | `OR`, `RR`, `RD` |
| Peto, Fixed | `"pooling": "Peto", "model": "fixed"` | `OR` |

Mantel-Haenszel and Peto work on 2×2 tables, so every study needs its counts.
RevMan's "M-H, Random" is DerSimonian-Laird with the heterogeneity statistic
taken about the Mantel-Haenszel estimate, so it takes no other τ² estimator
or interval method, and ReMeta refuses combinations RevMan does not document
rather than invent one.

Random-effects results also carry a 95% prediction interval, the range in
which the effect of a new study would be expected to fall, using Higgins,
Thompson and Spiegelhalter's t-based form. It needs at least three studies.

Cochran's Q, τ² and I² are reported for every model. I² is computed from Q,
as RevMan reports it, whichever τ² estimator is used.

Zero cells in a 2×2 table get RevMan's default 0.5 continuity correction,
added to all four cells of that study, when a zero would otherwise leave the
effect or its variance incomputable: any zero cell for an odds or risk ratio,
and for a risk difference only when one arm has no events and the other has
nothing else.

A study with **no events in either arm** is a different case: it carries no
information about the contrast, and correcting it would hand it a real pooled
weight it has not earned. So does its mirror image, a study in which **every
participant in both arms had the event**; RevMan treats both as undefined for
odds and risk ratios. Such studies are dropped, and every exclusion is listed
in the report and in the JSON, because a silently dropped row is as
misleading as a silently wrong one. Pass `include_double_zero=True` to the
Python API to pool them under the correction instead, which is what some
meta-analysis software does and what reproducing that software requires.

## Understanding the output

Every analysis lands in exactly one severity class:

| Class | What happened | Needs review |
| --- | --- | --- |
| `DIRECTION REVERSED` | The pooled effect crossed the null. The review's direction was wrong. | yes |
| `CANNOT BE POOLED` | Fewer than two studies survive. The result cannot be reproduced without the retracted work. | yes |
| `SIGNIFICANCE CHANGED` | The effect kept its direction but crossed the 0.05 boundary, in either direction. | yes |
| `UNVERIFIED` | The reproduction gate failed. No verdict was formed. | not a finding; fix the input |
| `SUBSTANTIAL SHIFT` | The estimate moved by at least 10% without changing the verdict. | no |
| `MINIMAL SHIFT` | The estimate moved by less than 10%. | no |
| `NO RETRACTIONS` | Nothing in this file is marked retracted. | no |

The 10% mark, and the 30% and 50% marks used in the literature, come from the
JAMA Internal Medicine recalculation cited above; `--threshold` changes it.
Direction reversal is only flagged when the original result was significant,
because a non-significant estimate drifting across the null is noise rather
than a reversal.

Beside that ladder, every recalculation is also scored with the outcome
definitions of VITALITY Study I, the BMJ cohort cited above, so a batch of
results can be compared with the published figures. The report prints the
criteria met on a `VITALITY criteria` line, and the JSON carries them as a
`vitality` object:

| Flag | VITALITY's definition |
| --- | --- |
| `direction_changed` | The estimate moved to the other side of the null, whatever its significance. |
| `significance_changed` | p crossed 0.05, either way. |
| `both_changed` | Both of the above. |
| `magnitude_changed_over_50pct` | The estimate changed by more than 50% (on the reporting scale; the paper does not state one). |
| `substantially_affected` | Direction and significance both changed, or direction changed while p stayed significant. |
| `no_evidence_remains` | Every study was retracted. VITALITY counts this as a change in direction, significance and magnitude, and so does ReMeta. |

The flags are null when no comparison is made: when the gate failed, or when
a single study survives, because ReMeta does not pool one study.

### HTML report

Add `--html` to write the same results as one self-contained web page, with a
forest plot per analysis:

```bash
remeta check data/examples/*.json --html report.html
```

![A ReMeta HTML report: the gate, the verdict, and a forest plot with the retracted study marked and the pooled estimate shown before and after removing it](docs/images/report-example.png)

The file needs no network and no installation to open: styles and the small
tooltip script are inline. Retracted studies are marked in words as well as in
colour, every row can be reached from the keyboard, the page follows the
reader's light or dark setting, and every number in a plot is repeated in a
table beneath it. Ratio measures are drawn on a log axis centred on 1; an
interval too wide for the axis is clipped and drawn with an arrow. The report
must be an `.html` file and is never written over one of the inputs.

Exit codes make ReMeta usable in a pipeline:

| Code | Meaning |
| --- | --- |
| `0` | Nothing needs human review. |
| `1` | At least one analysis needs human review. |
| `2` | Usage or data error. |
| `3` | At least one analysis failed the reproduction gate, so no verdict could be issued for it. |

`3` outranks `1`: if part of a batch could not be verified, that is the
strongest thing ReMeta can honestly say about the batch.

`--json` prints the same information as machine-readable JSON, including a
`gate` object with a named comparison per value, both pooled results, the
severity class, any excluded studies and the notes. An analysis that failed
the gate carries `"actionable": false` and a null `recalculated`.

## Validation

The pooling engine is checked against the **BCG vaccine meta-analysis**
(Colditz et al. 1994), the standard reference dataset for meta-analysis
software. ReMeta reproduces its published DerSimonian-Laird values:

| Quantity | Published reference | ReMeta |
| --- | --- | --- |
| Pooled log RR | −0.7141 | −0.7141 |
| Standard error | 0.1787 | 0.1787 |
| Risk ratio (95% CI) | 0.4896 (0.3449–0.6950) | 0.4896 (0.3449–0.6950) |
| τ² | 0.3088 | 0.3088 |
| Cochran's Q (df = 12) | 152.23 | 152.23 |
| I² | 92.1% | 92.1% |

That is a check against independent implementations of the same estimators,
not a test of the code against itself, and it runs on every commit. Anyone
can verify it in R with `metafor::dat.bcg`.

The other estimators, interval methods and effect-size conventions are
checked the same way, against values computed by statsmodels and scipy and
frozen into the test suite, so the package itself stays standard-library
only. The table of what is checked against what is in
[docs/VALIDATION.md](docs/VALIDATION.md).

Every number in this README is listed in [CLAIMS.md](CLAIMS.md) with its
source or the test that proves it, and continuous integration fails if a
number appears here without an entry there.

**The change flags are checked against real recalculations.** VITALITY
Study I published the before-and-after results of the 3,902 meta-analyses it
recalculated. Run over all of them, ReMeta's flags reproduce the paper's
counts to within 16 analyses each: for example, 397 direction changes
against the paper's 392, and 693 significance changes against 692.
`python scripts/validate_vitality.py` prints the full comparison.

**The whole pipeline is not yet externally validated.** That check starts
from pooled results. ReMeta has not yet been run from study-level data
against the 166 hand-recalculated meta-analyses that would confirm it reaches
the same verdicts end to end. Until that is done, ReMeta is a plausible tool
rather than a validated one. [docs/VALIDATION.md](docs/VALIDATION.md) sets out
what is validated today, what is in progress, and the pass/fail criteria
stated in advance.

## Limitations

- **Extraction is not solved.** ReMeta works on the numbers you give it. Getting
  study-level data out of published PDFs, tables and supplements is a separate,
  unsolved problem, and it is the real bottleneck in practice.
- **Garbage in, garbage out.** The recalculation is only as good as the extracted
  inputs and the `retracted` flags you set. ReMeta does not decide whether a study
  is trustworthy; retraction status is an input.
- **Conventional defaults, deliberately.** DerSimonian-Laird with normal-approximation
  intervals is the default because the question is what *this* review would have
  concluded without the retracted study, and most reviews used it. REML, ML,
  Paule-Mandel and Hartung-Knapp are available when the analysis declares them;
  switching silently would change the answer for reasons unrelated to the retraction.
- **Different methods give different numbers.** A review that used a method ReMeta
  does not implement, such as a Bayesian or generalised linear mixed model, may not
  reproduce. That is what the reproduction gate is for, and a failed reproduction is
  a verification problem, not a finding.
- **Few-study analyses need caution.** Normal-approximation intervals and
  DerSimonian-Laird τ² are both unreliable when only a handful of studies remain,
  which is exactly the situation a retraction creates.
- **Rare events.** The 0.5 continuity correction is known to bias odds ratios toward
  the null when events are rare.
- **Not a replacement for expert review.** The output is a ranked queue for a human.
  Nothing here should change a guideline without a person reading it.
- **Out of scope for now:** network meta-analysis, individual participant data, and
  dose-response models.

## CLI reference

```
remeta [--version] [--help] COMMAND ...
```

### `remeta check FILE [FILE ...]`

Reproduce the pooled estimate, remove the studies marked `"retracted": true`,
recalculate, and classify what changed. Multiple analyses are reported
most-severe first.

| Option | Effect |
| --- | --- |
| `--json` | Print machine-readable JSON instead of a report. |
| `--loo` | Also show a leave-one-out influence table. |
| `--html FILE` | Also write a self-contained HTML report with forest plots. See [HTML report](#html-report). |
| `--threshold PCT` | Percent change counted as substantial (default 10). |
| `--no-color` | Disable coloured output. |

### `remeta fragility FILE [FILE ...]`

Report which single study each pooled result depends on most, and by how much
the estimate would move without it. This needs no retraction to have
happened: a review whose result hinges on one trial is fragile whether or not
that trial has been questioned yet.

| Option | Effect |
| --- | --- |
| `--threshold PCT` | Percent shift at which a result is called fragile (default 20). |
| `--no-color` | Disable coloured output. |

### `remeta fingerprint FILE [FILE ...]`

Run every method ReMeta implements that the data allow, keep those that
reproduce the published estimate and interval, and report whether they agree
on the retraction verdict. See [Method fingerprint](#method-fingerprint).

| Option | Effect |
| --- | --- |
| `--json` | Print machine-readable JSON: every method tried, its numbers, gate state and verdict. |
| `--threshold PCT` | Percent change counted as substantial (default 10). |
| `--no-color` | Disable coloured output. |

### `remeta retractions FILE [FILE ...]`

Look up each study's DOI in Crossref and compare its retraction notices with
the file's `retracted` flags. See [Finding the retractions](#finding-the-retractions).

| Option | Effect |
| --- | --- |
| `--json` | Print every lookup, its notices and status, as JSON. |
| `--write FILE` | Save a copy with the retractions Crossref reports marked. Must be a new `.json` file. |
| `--mailto EMAIL` | Contact address to send to Crossref. Nothing is sent unless you give one. |
| `--no-color` | Disable coloured output. |

### `remeta template`

Print a small, valid analysis to start from: three placeholder studies for a
measure and kind of input, with the published-result fields left to fill in.

| Option | Effect |
| --- | --- |
| `--measure MEASURE` | `RR` (default), `OR`, `RD`, `IRR`, `HR`, `MD` or `SMD`. |
| `--input KIND` | `counts`, `interval`, `means` or `effect`. Defaults to what papers usually print for the measure. |
| `--csv` | A spreadsheet-style CSV instead of JSON. |
| `--output FILE` | Write to `FILE` instead of printing. An existing file is never overwritten. |

Colour is also disabled automatically when output is not a terminal, or when
the `NO_COLOR` environment variable is set.

## Python API

```python
from remeta import Severity, analyse, fragility, load

for ma in load("data/examples/example-significance-loss.json"):
    impact = analyse(ma)

    # The gate is on every result, and analyse() has already enforced it.
    print(ma.id, impact.gate.state.value, impact.gate.describe())
    # example-significance-loss reproduced
    #   reproduces the published estimate and interval (absolute rule)

    if impact.severity is Severity.UNVERIFIED:
        continue                      # no verdict exists to read

    print(" ", impact.severity.value, impact.summary())
    #   significance_change 0.735 -> 0.843 (+14.7%), p 0.0238 -> 0.112

    if impact.severity.actionable:
        print("  needs human review")

    study, shift = fragility(ma)
    print(f"  most influential study: {study} ({shift:+.1f}%)")
```

The public surface is small and importable straight from `remeta`:

| Name | Purpose |
| --- | --- |
| `load`, `from_dict` | Read `MetaAnalysis` objects from JSON, CSV or TSV files, or from dictionaries. |
| `Study`, `MetaAnalysis` | The data model. |
| `pool`, `pool_meta` | Pool a set of studies into a `PooledResult`. |
| `effect_size` | Effect and variance for one study, on the analysis scale. |
| `analyse` | Recalculate without retracted studies; returns an `Impact`, with `VitalityFlags` on `.vitality`. |
| `Severity` | The severity classes, with `.rank` and `.actionable`. |
| `GateState`, `Gate`, `GateComparison` | The gate result and its per-value comparisons. |
| `check_gate` | The reproduction gate; returns a `Gate` with a `GateState`. |
| `fingerprint`, `FingerprintVerdict` | Which methods reproduce the published result, and whether they agree. |
| `leave_one_out`, `fragility` | Influence analysis. |
| `render_html` | The HTML report for a list of `(MetaAnalysis, Impact)` pairs. |
| `remeta.retractions.check_analysis` | Crossref lookups for every study's DOI, with `mark_retractions` to apply them. |
| `DataError` | Raised for every input problem, with a readable message. |
| `DoubleZeroError` | A `DataError` subclass for a study with no events in either arm, or with the event in everyone in both. |

Invalid input raises `DataError` and nothing else, so a batch job can catch
one exception type and keep going.

## Development

```bash
git clone https://github.com/guthib241/ReMeta.git
cd ReMeta
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
```

There is nothing else to install. To build the distributions:

```bash
python -m pip install build
python -m build
```

## Testing

```bash
python -m unittest discover
```

Add `-v` to see the test names. The suite checks the statistics against
independent implementations: published BCG values, scipy for the
distributions, statsmodels and direct likelihood maximisation for every τ²
estimator and interval, statsmodels for Mantel-Haenszel and the SMD, and
Stata's `metan` for Mantel-Haenszel and Peto. It also covers effect sizes from
every kind of input, zero cells and double zeros, input validation and error
messages, every severity class and gate state, the fingerprint (including a
seeded round trip that recovers the true method from 150 published
analyses), CSV input, the HTML report, and the command line with its exit
codes. Every command output shown in this README is compared with the live
command.

The reference values are frozen in `tests/fixtures/reference_values.json` by
`scripts/make_reference_fixtures.py`, which needs numpy, scipy and
statsmodels; run it in a separate virtual environment, never the package's
own.

Continuous integration runs the suite on Python 3.10 through 3.13, then runs
every command shown in this README and asserts its exit code, checks that
every number in this README is accounted for in `CLAIMS.md`, and verifies the
package still imports nothing outside the standard library.

## Contributing

Bug reports, validation datasets and code are all welcome. See
[CONTRIBUTING.md](CONTRIBUTING.md) — the short version is that any change to
the statistics needs a validation case from a published analysis, and ReMeta
stays dependency-free.

The single most useful contribution right now is digitised forest plots from
published meta-analyses that included retracted studies, with
`reported_estimate` filled in from the paper so the reproduction gate can
check them. If ReMeta disagrees with a published analysis or another
program, please open a "Wrong result" issue. Security reports go through
[SECURITY.md](SECURITY.md), and [CHANGELOG.md](CHANGELOG.md) lists what
changed in each release.

## References

- Xu C, Fan S, Tian Y, et al. Investigating the impact of trial retractions on
  the healthcare evidence ecosystem (VITALITY Study I): retrospective cohort
  study. *BMJ*. 2025;389:e082068.
  [doi:10.1136/bmj-2024-082068](https://doi.org/10.1136/bmj-2024-082068)
- Graña Possamai C, Cabanac G, Perrodeau E, Ghosn L, Ravaud P, Boutron I.
  Inclusion of Retracted Studies in Systematic Reviews and Meta-Analyses of
  Interventions: A Systematic Review and Meta-Analysis. *JAMA Intern Med*.
  2025;185(6):702-709.
  [doi:10.1001/jamainternmed.2025.0256](https://doi.org/10.1001/jamainternmed.2025.0256)
- Avenell A, Bolland MJ, Gamble GD, Grey A. A randomized trial alerting
  authors, with or without coauthors or editors, that research they cited in
  systematic reviews and guidelines has been retracted. *Account Res*. 2022.
  [doi:10.1080/08989621.2022.2082290](https://doi.org/10.1080/08989621.2022.2082290)
- DerSimonian R, Laird N. Meta-analysis in clinical trials. *Control Clin
  Trials*. 1986;7(3):177-188.
- Higgins JPT, Thompson SG. Quantifying heterogeneity in a meta-analysis.
  *Stat Med*. 2002;21(11):1539-1558.
- Higgins JPT, Thompson SG, Spiegelhalter DJ. A re-evaluation of
  random-effects meta-analysis. *J R Stat Soc Ser A Stat Soc*.
  2009;172(1):137-159.
- Deeks JJ, Higgins JPT, on behalf of the Cochrane Statistical Methods Group.
  *Statistical algorithms in Review Manager*. Cochrane; 2022. (And the 2010
  edition for Review Manager 5.)
- Paule RC, Mandel J. Consensus values and weighting factors. *J Res Natl Bur
  Stand*. 1982;87(5):377-385.
- Viechtbauer W. Bias and efficiency of meta-analytic variance estimators in
  the random-effects model. *J Educ Behav Stat*. 2005;30(3):261-293.
- Hartung J, Knapp G. A refined method for the meta-analysis of controlled
  clinical trials with binary outcome. *Stat Med*. 2001;20(24):3875-3889.
- Sidik K, Jonkman JN. A simple confidence interval for meta-analysis.
  *Stat Med*. 2002;21(21):3153-3159.
- Mantel N, Haenszel W. Statistical aspects of the analysis of data from
  retrospective studies of disease. *J Natl Cancer Inst*. 1959;22(4):719-748.
- Robins J, Breslow N, Greenland S. Estimators of the Mantel-Haenszel variance
  consistent in both sparse data and large-strata limiting models.
  *Biometrics*. 1986;42(2):311-323.
- Greenland S, Robins JM. Estimation of a common effect parameter from sparse
  follow-up data. *Biometrics*. 1985;41(1):55-68.
- Yusuf S, Peto R, Lewis J, Collins R, Sleight P. Beta blockade during and
  after myocardial infarction: an overview of the randomized trials. *Prog
  Cardiovasc Dis*. 1985;27(5):335-371.
- Hedges LV. Distribution theory for Glass's estimator of effect size and
  related estimators. *J Educ Stat*. 1981;6(2):107-128.
- Borenstein M, Hedges LV, Higgins JPT, Rothstein HR. *Introduction to
  Meta-Analysis*. Wiley; 2009.
- Colditz GA, Brewer TF, Berkey CS, et al. Efficacy of BCG vaccine in the
  prevention of tuberculosis: meta-analysis of the published literature.
  *JAMA*. 1994;271(9):698-702.

If you use ReMeta in research, please cite the underlying methodological work
as well as this tool. [CITATION.cff](CITATION.cff) has the citation for
ReMeta itself, and GitHub's "Cite this repository" button reads it.

## License

MIT. See [LICENSE](LICENSE).
