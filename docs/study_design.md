# Study design

## Type of study

A **secondary analysis of primary public expression data**, with a
sensitivity-analysis design layered on top.

No new samples were collected, no experimental validation was performed, and no
published effect estimate was pooled. Every per-cohort statistic reported was
re-derived from the primary expression matrices. This distinction matters: it makes
the study an individual-dataset reanalysis rather than a literature meta-analysis
of reported results.

## Design in one paragraph

Eight public GEO series were assembled. Seven whole-blood cohorts (456 samples;
239 T2D, 217 control) form the primary analysis; the eighth (GSE185011, PBMC, 10
samples) is a separately labelled sensitivity analysis and is never pooled with
whole blood. Within the primary analysis, each analytical choice was varied one
factor at a time — differential-expression method, replication criterion, cohort
inclusion, gene-identifier handling, cell-composition adjustment, and validation
device — and the effect on the conclusion was measured. A 1,000-replicate
simulation then characterised the replication criteria themselves under known
truth, which observed data cannot do.

## Comparison made

Binary **case–control**: T2D versus control, within cohort, then synthesised across
cohorts.

**Clinical severity metadata (HbA1c, duration, treatment) are unavailable for most
cohorts**, so the comparison cannot be stratified by disease severity, duration or
therapy. The design is therefore coarser than the biology it addresses, and this is
a stated limitation rather than an oversight.

## What varies, and what is held fixed

| Factor | Levels examined |
|---|---|
| differential-expression method | 4 where data permit (2 in two cohorts) |
| replication criterion | 4 variants of the published criterion + fixed-effect synthesis |
| cohort inclusion | full analysis + 7 leave-one-cohort-out analyses |
| gene identifiers | pre- and post-harmonisation to current HGNC symbols |
| cell-composition adjustment | unadjusted and adjusted (adjustment refused for 3 of 8 cohorts) |
| validation device | 4, distinguished by selection repetition and held-out evaluation |
| tissue scope | whole blood only; PBMC separately; GSE184050 in and out |

Held fixed: a single annotation release (GENCODE v44) for all biotype assignment,
and the stability-class definitions, which were written down before any
leave-one-out result existed.

## What the design can support

- A statement that the published criterion returns no significant gene in these
  data, with the effect sizes at which that null is informative quantified.
- A quantified statement of how much each analytical choice moves the result.
- A characterisation of the replication criteria's error behaviour under known
  truth.
- A measurement of how much of the lncRNA track is testable at all.
- A measurement of how much apparent signal is attributable to cell composition.

## What the design cannot support

- **Causal or mechanistic claims.** No perturbation, no functional assay.
- **A claim of replication.** Every cohort used to select genes is also used to
  evaluate them, except in the two devices explicitly designed to avoid it. Moderate
  stability under cohort removal is not replication.
- **A claim of biological absence.** Low power below ~1.3-fold and the lncRNA
  coverage limits mean non-detection is frequently uninformative.
- **Resolution of the cell-composition confound.** It is measured, not removed.
  That would need measured cell counts, or sorted-cell or single-cell data.
- **Transcript-level conclusions.** Transcript resolution exists in one cohort only.
- **Prospective inference.** See below.

## Specification status

**This study is not prospectively registered**, and nothing in it should be
described as such.

Where advance specification does apply, it is this: the stability-class
thresholds were fixed before any leave-one-cohort-out result was computed, and
the verification gate reads them at run time from the file that defines them
rather than from a constant in the analysis code — so a later change to a
threshold fails the gate instead of passing silently.

Findings that are exploratory rather than confirmatory are identified as such
where they are reported. The functional-enrichment and promoter-motif results
in particular are exploratory.

## Statistical considerations built into the design

- **Unequal group sizes are a design feature of the available data, not a flaw to
  be corrected away.** Cohorts range from 130 samples to 10, and the cohort with
  the largest case group is not the largest cohort. Leave-one-cohort-out exists
  because of this.
- **Coverage stratification interacts with correction.** Genes measured in
  different numbers of cohorts are not exchangeable, and correcting within coverage
  stratum rather than globally changes the error behaviour measurably — which is
  why both are reported.
- **Dependence is tracked explicitly.** The cross-cohort transfer rows are
  statistically dependent and are summarised at the level of ordered cohort pairs.

Detail: [`statistical_methods.md`](statistical_methods.md).
