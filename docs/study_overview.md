# Study overview

## The problem

Whole blood is an attractive tissue for type 2 diabetes (T2D) biomarker discovery.
It is obtained without invasive sampling and it carries the monocyte, inflammasome
and neutrophil biology implicated in disease pathogenesis. Public archives now hold
enough whole-blood T2D expression series to attempt cross-study synthesis.

In practice the individual studies are small, use heterogeneous platforms, and
disagree about which genes change. A 2025 eight-cohort meta-analysis stated the
problem directly — "extremely poor overlap of DEGs identified in various studies" —
and reported only five genes consistently down-regulated in three or more cohorts.
That analysis covered protein-coding genes only.

## Why this needs careful assessment rather than another gene list

Six properties of this data type make a cross-study result fragile, and each is
measurable rather than merely arguable:

**Between-cohort reproducibility.** Group sizes across the available series range
from 130 samples to 10. A synthesis dominated by one cohort is not a synthesis.

**Statistical calibration.** A well-behaved marginal p-value distribution is
frequently offered as evidence that a pipeline is trustworthy. It is not the same
property as false-discovery control, and the two can diverge sharply when cohorts
carry different confounding.

**Biological heterogeneity.** Cohorts differ in ascertainment, comorbidity and
treatment. A gene can be real in one population and absent in another without
either result being an error.

**Blood-cell composition.** Whole blood is a mixture. A difference in neutrophil
fraction between cases and controls produces an expression difference that looks
identical to altered transcription within a cell type.

**Transcript annotation and measurement coverage.** Platform generations disagree
about gene identifiers, and a gene measured in three cohorts cannot be assessed by
a criterion that requires six.

**lncRNA detectability.** Long non-coding RNAs are annotated more sparsely and less
stably than protein-coding genes and are expressed at lower levels, so all of the
above bite harder. This makes the lncRNA biotype a useful stress test for
cross-study methods — and it means a negative lncRNA result needs careful
separation from an untestable one.

## What was done

Seven public whole-blood cohorts (456 samples; 239 T2D, 217 control) were
reanalysed from primary expression matrices — no published effect estimate was
pooled. Each analytical choice was then varied, one factor at a time: the
differential-expression method, the replication criterion, the inclusion of each
cohort, the handling of gene identifiers, and adjustment for blood-cell
composition. A 1,000-replicate simulation characterised the replication criteria
themselves under known truth.

An eighth series (GSE185011) is peripheral blood mononuclear cells rather than
whole blood and is reported as a separately labelled sensitivity analysis, never
pooled.

## What the study contributes

The systematic measurement of how the reported conclusions move under those
choices. Concretely:

- the published replication criterion returns no significant gene, and the
  conditions under which that null is informative are quantified rather than
  assumed;
- the replication criteria in common use are characterised for false-discovery and
  family-wise error behaviour under realistic heterogeneity, and they differ
  measurably;
- the proportion of the lncRNA track that is *testable at all* is measured, which
  turns out to bound the lncRNA conclusion more tightly than any statistical result
  does;
- the share of apparent signal attributable to cell composition is measured;
- two exploratory biological findings are reported with their dependence on the
  study's own positive controls made explicit.

## What the study does not contribute

It generated no new samples and ran no experimental validation. It introduces no
new statistical method, algorithm, software tool or database — the methods are
established ones (DESeq2, limma, edgeR, Welch's t-test, Stouffer synthesis,
fixed-effect inverse-variance synthesis, xCell, HOCOMOCO motif scanning), applied
carefully and benchmarked.

It does not establish a reproducible whole-blood lncRNA biomarker signature for
T2D. It also does not show that no such signature exists; most of the lncRNA track
could not be tested.

## Next

- the questions in full: [`research_questions.md`](research_questions.md)
- the design and its limits: [`study_design.md`](study_design.md)
- what was found: [`results_summary.md`](results_summary.md)
