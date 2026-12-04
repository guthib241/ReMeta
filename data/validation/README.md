# Validation data

## `vitality-study-1.csv`

The 3,902 meta-analyses that VITALITY Study I replicated, each with its pooled
result before and after the retracted trials were removed. ReMeta uses it to
check that its change flags reproduce the study's published counts; see
`scripts/validate_vitality.py` and
[docs/VALIDATION.md](../../docs/VALIDATION.md).

**Source.** Xu C et al. Investigating the impact of trial retractions on the
healthcare evidence ecosystem (VITALITY Study I): retrospective cohort study.
*BMJ* 2025;389:e082068, [doi:10.1136/bmj-2024-082068](https://doi.org/10.1136/bmj-2024-082068).
Data file "All in one final - 30_Dec updated 3.xlsx", sheet "Remove dup", from
the Open Science Framework project *Impact of retracted RCTs for Evidence
Synthesis*, <https://osf.io/7eazq/>, file <https://osf.io/ukg3j/> (modified
2025-01-11; SHA-256 of the downloaded workbook
`8476ee530354b7f071aacded86d4dbfd2b365811b6d765ab4e1f7486942e75a1`).

**Licence.** © 2024 Chang Xu, released under the
[Creative Commons Attribution 4.0 International licence](https://creativecommons.org/licenses/by/4.0/).
This derived file is shared under the same licence.

**Changes made.** Only the sheet "Remove dup" (one row per replicated
meta-analysis, duplicates removed by the authors) is kept, and only these
columns: `srfile`, `doi`, `srid`, `maid`, `noofstudies`, `noofretraction`,
`methods`, `effectsize`, `type`, and the pooled estimate, interval bounds and
p-value with all studies (`all_es`, `all_lci`, `all_uci`, `all_p`) and with the
retracted trials excluded (`exclude_es`, `exclude_lci`, `exclude_uci`,
`exclude_p`). Numbers are written as the shortest decimal that reproduces the
stored value, so 0.56000000000000005 becomes 0.56. Nothing else is altered.
Where every study was retracted, the authors recorded the "excluded" result as
zeros.

The file holds pooled results only, not study-level data, so it tests how
ReMeta classifies a change, not how it pools.
