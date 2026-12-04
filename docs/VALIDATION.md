# Validation

ReMeta recomputes numbers that may end up informing clinical decisions. The
statistics therefore have to be checkable by someone who does not trust us.

This document states exactly what is validated today, what is not, and the
criteria by which the outstanding work will be judged — including the failure
criterion, stated in advance.

---

## Validated

### The pooling engine

The engine is validated against the **BCG vaccine meta-analysis** (Colditz et
al., *JAMA*, 1994): 13 trials of BCG vaccination against tuberculosis. This is
the standard reference dataset for meta-analysis software, and its
DerSimonian-Laird results are reproduced by independent implementations.

Running `pool(bcg_studies, "RR", model="random")`:

| Quantity | Published reference | ReMeta |
| --- | --- | --- |
| Pooled log RR | −0.7141 | −0.7141 |
| Standard error | 0.1787 | 0.1787 |
| Risk ratio | 0.4896 | 0.4896 |
| 95% CI | 0.3449 – 0.6950 | 0.3449 – 0.6950 |
| τ² (DerSimonian-Laird) | 0.3088 | 0.3088 |
| Cochran's Q | 152.23 (df = 12) | 152.23 (df = 12) |
| I² | 92.1% | 92.1% |

Fixed-effect pooling gives log RR −0.4303, which also matches. The gap between
the two models on this dataset is large, which makes it a good test: an error
in τ² estimation would show up immediately rather than hiding.

These are asserted in `tests/test_remeta.py::TestPoolingAgainstReference` and
run on every commit and pull request.

**Anyone can check this independently** in R:

```r
library(metafor)
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
rma(yi, vi, data=dat, method="DL")
```

### Heterogeneity estimators, intervals and effect sizes

Everything beyond DerSimonian-Laird is checked against values computed by
independent code in numpy, scipy and statsmodels, by
`scripts/make_reference_fixtures.py`, and frozen in
`tests/fixtures/reference_values.json`. The package itself never imports
them; the test suite reads the frozen numbers on every commit.

| What | Reference implementation | Tests |
| --- | --- | --- |
| Student-t and chi-square tails and quantiles | `scipy.stats` | `tests/test_distributions.py` |
| DerSimonian-Laird and Paule-Mandel τ² | `statsmodels.stats.meta_analysis` | `TestTau2EstimatorsAgainstReferences` |
| REML and ML τ² | direct numerical maximisation of the (restricted) likelihood in scipy, polished by a bracketing root-finder on the score | same |
| Hartung-Knapp-Sidik-Jonkman intervals | statsmodels (`use_t`) and the closed form | `TestHartungKnapp` |
| Prediction intervals | scipy t quantiles, Higgins, Thompson and Spiegelhalter 2009 | `TestPredictionInterval` |
| SMD, RevMan convention | `statsmodels.stats.meta_analysis.effectsize_smd` | `TestMeansAndStandardDeviations` |
| SMD, exact correction | `scipy.special.gammaln` | same |
| Mantel-Haenszel OR (Robins-Breslow-Greenland SE) and RR | `statsmodels` `StratifiedTable`, on raw and zero-cell-corrected tables | `TestMantelHaenszelAgainstStatsmodels` |
| Mantel-Haenszel OR, RR and RD, Peto OR, and their Q | Stata's `metan` on BCG, as metafor 5.2-1's own tests pin it to four decimals | `TestMantelHaenszelAgainstStata`, `TestPeto` |

Six datasets are used, from strongly heterogeneous (BCG) to τ² = 0 exactly,
with two and three studies included because that is where estimators break.
Agreement is required to seven decimal places. On top of those, the REML
estimate on metafor's canonical `dat.bcg` example (τ² 0.3132, log RR −0.7145,
SE 0.1798) is asserted directly.

The formulas themselves come from the software they reproduce, checked
against the source documents rather than recalled:

- **RevMan's SMD** is Hedges' adjusted g with J = 1 − 3/(4N − 9) and
  SE = √(N/(n₁n₂) + g²/(2(N − 3.94))): Deeks and Higgins, *Statistical
  algorithms in Review Manager*, May 2022 (and the August 2010 edition for
  RevMan 5), section "Standardized difference in means".
- **metafor's SMD** applies `cmicalc(mi, method=correct)` with `correct=TRUE`,
  which is the exact gamma-function factor, and for the default
  `vtype="LS"` uses `1/n1i + 1/n2i + yi^2/(2*npi)` with `npi` = n₁ + n₂:
  metafor 5.2-1 source, `R/escalc.r` and `R/cmicalc.r`.
- **Printed intervals** become variances through their width, the standard
  approach for generic inverse-variance data (Cochrane Handbook, chapter 6,
  sections 6.3.1 and 6.3.2), on the log scale for ratio measures.

ReMeta agrees with `metan` on every printed digit, including the risk
difference's z of 11.56: RevMan and `metan` both use the Greenland-Robins
(1985) variance, where metafor uses Sato, Greenland and Robins (1989) and
reports 11.47. With one study, each Mantel-Haenszel variance reduces to the
study's own (Woolf's for an odds ratio, Katz's for a risk ratio), and the
tests assert that identity too.

For zero cells, each study enters the Mantel-Haenszel sums with exactly the
counts its own effect is computed from: 0.5 added to every cell of a
zero-cell study for an odds or risk ratio, counts as given for a risk
difference and for Peto. metafor's `rma.mh` source records that RevMan and
`metan` add 0.5 to zero-cell studies; metafor's own default does not, which
is a real difference between programs on sparse data, and one the gate will
show. Whether RevMan also corrects a zero-cell study inside the
Mantel-Haenszel risk difference is not stated in its documentation; ReMeta
uses the counts as given there, and if a review differs, the gate will say
so rather than ReMeta guessing.

Known, deliberate differences from those references:

- statsmodels reports the raw DerSimonian-Laird moment estimate, which can be
  negative. ReMeta truncates it at zero, as RevMan and metafor do, and the
  fixtures compare against statsmodels' fixed-effect result in that case.
- I² is computed from Q, (Q − df)/Q, which is the formula in RevMan's
  documentation. metafor computes I² from τ² instead. The two agree under
  DerSimonian-Laird and differ under other estimators.

### The change flags, against VITALITY Study I

VITALITY Study I (Xu et al., *BMJ* 2025;389:e082068) replicated 3,902
meta-analyses that included retracted trials, recalculated each without them,
and published the before-and-after pooled results on the Open Science
Framework under CC BY 4.0. That table is in
`data/validation/vitality-study-1.csv`, with its attribution, and
`scripts/validate_vitality.py` runs ReMeta's own flag code over every row:

| Outcome | Paper | ReMeta | Difference |
| --- | --- | --- | --- |
| Direction changed | 392 | 397 | +5 |
| Significance changed | 692 | 693 | +1 |
| Both changed | 218 | 222 | +4 |
| Either changed | 866 | 868 | +2 |
| Magnitude changed by more than 50% | 659 | 643 | −16 |
| Substantially affected | 218 | 225 | +7 |
| Reviews with a substantially affected analysis | 68 | 74 | +6 |

Every count is within 16 analyses, 0.41 percentage points of 3,902. Exact
agreement is not expected: the published file was last modified on 11
January 2025, after the counts were computed, and its values are rounded.
`tests/test_vitality_validation.py` pins ReMeta's counts and requires each to
stay within 20 of the paper's.

The data also settled two things the paper's text leaves open:

- **The scale of the magnitude change.** On the reporting scale ReMeta gets
  643; on the log scale it would be 1,001. ReMeta uses the reporting scale.
- **The all-retracted special case counts as a magnitude change.** The paper
  names the special case for direction and significance only, but without its
  205 analyses the magnitude count is 438, which the published 659 rules out.
  Before this check ReMeta left the flag empty for that case; it now sets it.

This validates the classification of a change, given the pooled results
before and after. The file has no study-level data, so it says nothing about
pooling, which is validated separately above.

### The reproduction gate

Before any verdict is formed, ReMeta recomputes the estimate **and the
confidence interval** the source declared, and the result governs what
happens next. This is enforced in `impact.analyse`, not described in prose:
an earlier version of this project promised it in the README while the code
only printed a warning.

Four outcomes, kept distinct on purpose:

| State | Condition | Consequence |
| --- | --- | --- |
| `REPRODUCED` | Estimate and both bounds within tolerance | verdict issued |
| `PARTIAL` | Everything reported is within tolerance, interval not reported | verdict issued, labelled |
| `FAILED` | Anything reported is outside tolerance | **no verdict**, severity `UNVERIFIED`, exit 3 |
| `UNANCHORED` | Nothing reported to compare against | verdict issued, labelled, ranked below every anchored result |

"We could not reproduce this" and "there was nothing to reproduce against"
are different situations and must never be reported as the same thing, which
is why `FAILED` and `UNANCHORED` are separate states rather than one boolean.

Two tolerance rules are applied, and the one that granted a pass is recorded:

- **absolute**: 0.01 on each compared value, or 0.03 summed across the
  estimate and both bounds.
- **precision**: half a unit in the last digit each value was printed to, so
  a published 0.49 admits 0.005.

Both comparisons carry a 1e-9 epsilon, because `0.345 - 0.34` is
`0.0050000000000000044` in binary floating point and a bare `<=` would reject
a value sitting exactly on the limit.
`TestGateTolerance::test_precision_boundary_uses_an_epsilon` guards that
boundary and should not be deleted for looking redundant.

`Severity.UNVERIFIED` is deliberately **not** actionable. It ranks above
`SUBSTANTIAL`, so it sorts high, but it is not a finding: ReMeta has nothing
to report about the review, only an input it could not verify. Putting it in
the same queue as a gated verdict is exactly what the gate exists to prevent.
`Severity.actionable` is therefore an explicit membership test rather than a
rank threshold, with a comment saying why.

The shipped reference dataset is asserted to reach `REPRODUCED`, so drift in
the pooling code fails the suite rather than silently changing published
numbers. `data/examples/example-unverified.json` asserts the opposite
direction: the gate must fire and refuse a verdict.

### Provenance of the tolerance thresholds

The absolute rule is the replication tolerance used by VITALITY Study I, the
largest replication of meta-analyses containing retracted trials to date
(Xu et al., *BMJ* 2025;389:e082068). Its Methods section, under
"Replication", states:

> We set a strict tolerable absolute difference as 0.01; we treated
> differences in the effect, the low boundary, and the upper boundary not
> exceeding 0.01 (or not exceeding 0.03 together) as fully replicated.

Under that rule VITALITY reproduced 3,902 of 4,095 eligible meta-analyses. It
attributes the remainder mostly to "incomplete and inconsistent reporting of
the raw input data and the exact parameters of the meta-analytic model",
which is the failure mode ReMeta's gate is built to surface rather than hide.

Adopting the same rule is what makes ReMeta's gate comparable to a published
replication effort. The precision rule is ReMeta's own addition, for values a
review printed to a single decimal place or as whole numbers, where 0.01
would be stricter than the paper's own rounding.

### Measures are only computed from inputs that can produce them

Returning a different quantity than the one requested is the worst class of
bug available here, because the output looks correct. Three cases are closed
by refusal rather than by approximation:

- A **hazard ratio** cannot be derived from a 2×2 table of counts. It needs
  time-to-event data. Supply the published hazard ratio with its interval, or
  `yi` and `vi`.
- **Group means** give a mean difference or a standardised mean difference,
  never a ratio. A ratio measure asked of a study that only has means is
  refused, with the fields that would work.
- An **incidence rate ratio** is a ratio of rates, so it needs person-time at
  risk per arm. ReMeta computes it as `log((a/PT1)/(c/PT2))` with variance
  `1/a + 1/c`, and refuses to substitute participant totals.
- A study with **no events in either arm** carries no information about a
  ratio contrast, and its risk difference has a variance of exactly zero.
  The same holds for a study in which **every participant in both arms had
  the event**. RevMan adds its 0.5 correction to zero cells "except when
  ai = ci = 0 or bi = di = 0, when the relative effect measures ORi and RRi
  are undefined" (Deeks and Higgins 2022, "Empty cells"), and metafor's
  `drop00` drops studies with "no events (or all events) in both arms". Such
  studies are excluded from pooling, with every exclusion recorded on the
  result, in the report and in the JSON.

An earlier version of this code silently returned a log odds ratio when asked
for a hazard ratio, and a risk ratio when asked for an incidence rate ratio.
Until version 0.2.0 it also continuity-corrected an all-events study and
pooled it: for a risk ratio the corrected variance is tiny, and in the test
case such a study took 99.6% of the pooled weight.

### Software behaviour

The test suite also covers the method fingerprint, including a seeded round
trip in which 150 synthetic analyses are published to two decimals under a
random true method and the fingerprint recovers that method every time; CSV
input; the HTML report, including escaping of untrusted text; and
effect-size calculation from counts (including
zero cells, the continuity correction and double zeros), from printed
estimates with their intervals and from group means, input validation and
error messages, all seven severity classes, leave-one-out influence, and the
command line interface including its exit codes.

Continuous integration runs it on Python 3.10 through 3.13, runs every
command documented in the README and asserts each exit code, runs the quick
start verbatim on a clean checkout, checks that every number in the README is
accounted for in `CLAIMS.md`, and verifies the package still imports nothing
outside the standard library. A test compares the README's worked output
block against live output, so no number on the project's front page can go
stale.

That is software correctness, not scientific validation. It is listed here so
the distinction is not blurred.

---

## In progress

### The impact classification

The severity thresholds are not ours. They come from Graña Possamai et al.
(*JAMA Intern Med*, 2025), who recalculated 166 meta-analyses after removing
the retracted study and reported effect estimate evolution at the 10 / 30 /
50% marks. Using their thresholds is what makes ReMeta's output comparable to
a published recalculation.

**The outstanding milestone: reproduce all 166.** That study is the ground
truth. For each meta-analysis it recalculated, ReMeta should produce the same
effect estimate evolution and the same verdict on whether significance
changed.

- **Success criterion:** agreement with the human recalculation on the direction
  and significance verdict for at least 95% of the 166, with effect estimate
  evolution within 1 percentage point.
- **Failure criterion, stated in advance:** if agreement falls below 90%, the
  automated recalculation is not reliable enough for this purpose and the
  project should not proceed to deployment on live retraction feeds. That
  result would be worth publishing as a negative finding.

The VITALITY Study I flags are now checked against that study's own data
(see "The change flags, against VITALITY Study I" above). That covers how a
before-and-after pair is classified. The milestone above is still open
because it tests the whole path, from study-level data through pooling to the
verdict, on reviews recalculated by hand.

Until this is done, **ReMeta is a plausible tool, not a validated one**, and
the README says so. The severity ladder currently rests on the thresholds
being reasonable, not on evidence that ReMeta assigns them the way a human
recalculating by hand would.

### Broader estimator coverage

REML, ML, Paule-Mandel, Hartung-Knapp-Sidik-Jonkman, Mantel-Haenszel and
Peto are implemented as declared options and validated (above). Not
implemented: Bayesian models, generalised linear mixed models, exact and
other rare-event methods, and metafor's raw-count Mantel-Haenszel default.
Reviews that used them will fail the reproduction gate rather than be
silently compared under a different method.

### Extraction

Everything above assumes the forest plot numbers are already in hand. Getting
them out of published PDFs, tables and supplements is **not started and not
solved**, and it is the real bottleneck in practice. Extraction accuracy will
need its own validation against hand-extracted data before any end-to-end
claim can be made.

---

## Why conventional estimators

ReMeta's default is DerSimonian-Laird and inverse-variance pooling with
normal-approximation intervals. Better estimators exist (REML, Paule-Mandel,
Hartung-Knapp intervals), and ReMeta implements them, but only as options an
analysis declares.

Using them by default here would be a mistake. The question is *what would
this published review have concluded without the retracted study* — so ReMeta
must reproduce the method the review actually used. A different estimator
changes the answer for reasons unrelated to the retraction, which is precisely
the confound this tool exists to avoid.

The reproduction gate enforces this: if ReMeta cannot reproduce the estimate
the review printed, the recalculation is marked unverified rather than
reported as a finding.

---

## Limitations

Statistical and data limitations that hold even where ReMeta is working
correctly:

- **The inputs are yours.** ReMeta is only as good as the study-level data and
  the `retracted` flags supplied to it. It does not judge whether a study is
  trustworthy; retraction status is an input, not an output.
- **Normal-approximation confidence intervals by default**, matching RevMan.
  These are poor when very few studies remain — which is exactly what a
  retraction can cause. Hartung-Knapp is available for a review that used it,
  but is never substituted for one that did not (above).
- **DerSimonian-Laird τ² is unreliable with few studies**, and tends to be
  underestimated, which makes random-effects intervals too narrow. The same
  caution applies with more force after studies are removed.
- **0.5 continuity correction for zero cells**, matching RevMan's default. Known
  to bias odds ratios toward the null with rare events.
- **Double-zero and all-events studies are excluded by default.** RevMan
  excludes them from ratio measures too, but software differs here, so `include_double_zero=True`
  restores the corrected-and-pooled behaviour for reproducing software that
  includes them. The brief for this work asked for double zeros to be kept for
  risk differences, on the grounds that RD is estimable at zero. Its point
  estimate is indeed zero, but its variance is exactly zero, so an
  inverse-variance weight would be infinite. RD double zeros are therefore
  excluded with that reason recorded, which is a deliberate deviation.
- **Percentage change is computed on the reporting scale** (the ratio itself for
  ratio measures), matching how the published recalculations report "effect
  estimate evolution". On a log scale the same shift would look different.
- **Direction reversal is only flagged when the original result was
  significant.** A non-significant estimate crossing the null is noise, not a
  reversal.
- **The 0.05 significance boundary is a convention**, and a result moving from
  p = 0.049 to p = 0.051 is flagged as a significance change even though almost
  nothing about the evidence has changed. The percentage change and the
  confidence intervals are reported alongside it for exactly this reason.
- **Removing studies is not the only correct response to a retraction.** A review
  might instead need re-extraction, a different model, or a full reanalysis.
  ReMeta answers one specific, narrow question.
- **No support for** network meta-analysis, individual participant data,
  dose-response models, or multi-arm trials with shared control groups.
- **Not a replacement for expert review.** The output is a ranked queue for a
  human, and nothing in it should change a guideline without a person reading
  it.

---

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
- DerSimonian R, Laird N. Meta-analysis in clinical trials. *Control Clin
  Trials*. 1986;7(3):177-188.
- Higgins JPT, Thompson SG. Quantifying heterogeneity in a meta-analysis.
  *Stat Med*. 2002;21(11):1539-1558.
- Colditz GA, Brewer TF, Berkey CS, et al. Efficacy of BCG vaccine in the
  prevention of tuberculosis: meta-analysis of the published literature.
  *JAMA*. 1994;271(9):698-702.
