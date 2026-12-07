# Results

Values here are re-derived from the committed outputs named beside them, and are
checked by `scripts/manuscript/validate_manuscript_numbers.py` (87 of 87 claims
traced). The order follows the scientific narrative, not the development history.

---

## 1. Cohort composition and eligibility

Seven whole-blood cohorts contribute **456 samples (239 T2D, 217 control)**. Group
sizes are highly unequal — from 130 samples (55 T2D / 75 control) down to 10 (5/5)
— and the largest case group (74 T2D / 50 control) sits in a different cohort
again. **This drives much of what follows.**

Gene-level eligibility differs sharply by biotype:

| Biotype | Measurable in ≥3 whole-blood cohorts | Measurable in all 7 | Retention through the 7-cohort intersection |
|---|---:|---:|---:|
| protein-coding | 13,220 | — | **40.7%** |
| lncRNA | **984** | **94** | **1.8%** |

*Source: `results/revised/meta_analysis/gene_cohort_coverage.csv.gz`;
`results/revised/hobotnica/common_gene_space_composition.csv`.*

## 2. The published criterion returns no significant gene

**0 of 15,096 evaluable genes** reach FDR significance under the published
Stouffer-with-concordance criterion, **in any of its four variants**. This holds
after identifier harmonisation and after restriction to whole blood, with or
without the PBMC cohort.

The p-value distribution is calibrated: **λ = 1.08**.

> λ describes the marginal p-value distribution. It is **not** evidence of
> false-discovery control — see §4, where the simulation shows discoveries often
> do not survive cohort-specific confounding.

**What the null does and does not license.** Power against a genome-wide threshold
is **0.048 at d = 0.3** (1.20-fold) and **0.678 at d = 0.5** (1.36-fold), reaching
1.000 at d = 0.8 (1.63-fold). The null is therefore **uninformative below roughly
1.3-fold** and meaningfully constraining above roughly 1.6-fold. Several cohorts
cannot detect anything at genome-wide significance at any plausible effect size.

*Source: `results/revised/meta_analysis/criterion_variant_summary.csv`;
`results/revised/power/`.*

## 3. A more sensitive synthesis finds genes — none of which is stable

Fixed-effect inverse-variance synthesis returns **99 protein-coding and 7 lncRNA**
significant genes. Under the pre-specified leave-one-cohort-out assessment:

| Class | Protein-coding | lncRNA |
|---|---:|---|
| *highly stable* (all 7 LOO, effect within ±25%) | **0** | **0** |
| *moderately stable* (≥5 of 7, no sign change) | **60 distinct genes** (82 gene–method rows) | **1** — BAIAP2-DT |
| adjusted model, moderately stable | 8 protein-coding (+12 outside both tracks, none an lncRNA) | 0 |

These are **60 distinct genes, not 82 independent findings**: a gene qualifying
under several differential-expression methods contributes several gene–method rows.
**Three of the 60** qualify under all four methods, one under three, 11 under two,
and **45 under exactly one**.

**Moderate stability is not replication.** Removing GSE221521 — the cohort with the
largest case group, and the most influential under leave-one-out — **multiplies
discoveries tenfold and replaces roughly 90% of the list** (Jaccard 0.068; DESeq2:
60 significant genes become 726, of which 676 are new).

*Source: `results/revised/stage7/stability_classification.csv.gz`.*

## 4. Replication criteria differ measurably in error behaviour

A **1,000-replicate** simulation, parameterised from the observed per-cohort group
sizes and standard-error distributions.

**Under cohort-specific confounding** (`J_cohort_confounding`), empirical
false-discovery rate:

| Criterion | FDR | 95% CI |
|---|---:|---|
| fixed-effect synthesis | **0.579** | 0.161–0.852 |
| Stouffer integration | **0.414** | 0.082–0.834 |
| directional-concordance gate | **0.142** | **0.011–0.579** |

> **None of these demonstrates control at a nominal 5% level.** The intervals are
> wide and overlapping, so the *ordering* of the criteria is better supported than
> the values. The concordance gate is the best of the three and still does not
> establish nominal control.

**Under a complete null** (`A_complete_null`), family-wise error rate:

| Criterion | within coverage stratum | global |
|---|---:|---:|
| fixed effect | **0.216** | 0.064 |
| Stouffer | **0.219** | 0.051 |

Correcting within coverage stratum — a reasonable-looking choice that buys
sensitivity — raises the family-wise error rate **roughly fourfold**.

**And the gate has a coverage cost.** The directional-concordance gate cannot
declare any gene measured in fewer than six cohorts, which excludes
**745 of 984 evaluable lncRNAs (75.7%)** — a measured 3.3-fold biotype penalty.
**For the lncRNA track specifically, no single criterion in this family is
reliable.**

*Source: `results/revised/stage7/simulation_performance.csv`.*

## 5. Cell-composition adjustment removes most of the signal

Adjustment removes **75–98%** of within-cohort differential-expression signal,
almost identically for coding (88.0%) and non-coding (89.7%) genes. The adjusted
model leaves only **eight** stable protein-coding genes — too few to support the
downstream enrichment analysis. Adjustment was **refused for three of eight
cohorts** on stated statistical grounds.

> This is the single largest qualification on every expression result in this
> study. Unadjusted whole-blood differential expression cannot distinguish altered
> transcription within a cell type from an altered mixture of cell types.
> **xCell returns enrichment scores, not measured cell fractions.**

*Source: `results/revised/deconvolution/`.*

## 6. Identifier handling changed the candidate list

Harmonising identifiers to current HGNC symbols changed which genes appear. **Two
genes that rank among the highest before harmonisation are identifier artefacts**
rather than
biology. Of the previously proposed candidate genes, **EPHA2, TPCN1,
ZBED3, LAS1L, TM9SF4 and SIGLEC17P** are all evaluable in the whole-blood
meta-analysis reported here and **not significant** in it; **LINC02044 is not evaluable at all**,
having failed expression filtering in every cohort (measured in 0 of 7).

Symbol vintage is therefore a **scientific** matter in cross-study work, not a
clerical one.

*Source: `results/revised/meta_analysis/original_vs_revised.csv.gz`.*

## 7. Signature benchmarking: no transfer between cohorts

A chance-level H-score on the installed implementation is **~0.501, not 0**, so H
was read only against its own matched null and only within a cohort. Four devices
are reported separately because they answer different questions, and only two are
free of selection circularity.

Cross-cohort transfer: **624 whole-blood unadjusted cross-cohort rows** spanning
**42 ordered cohort pairs** at ~14.9 rows per pair.

> **These 624 rows are statistically dependent** — the same signature and the same
> target cohort recur across them. They are summarised at pair level, and they do
> **not** constitute 624 independent validations. An exact binomial test on them
> would be invalid and is not reported.

*Source: `results/revised/hobotnica/cross_cohort_transfer.csv`,
`nested_cv.csv`, `nested_cv_skipped.csv`.*

**Nested cross-validation was possible in only three cohorts** (n ≥ 30 per group).
The small held-out effect it found is concentrated in the smallest of those three —
the opposite of the ordering a shared signal would produce — in two cohorts that
have no sex or age metadata.

## 8. Positive controls: the machinery works; one biological control failed

Four tiers of positive control were tested. The pipeline recovers signal where
signal is known to exist, which bounds the null result usefully. But **TXNIP — the
strongest expected biological positive control — was not recovered.**

> A failed positive control bounds what the pipeline is *demonstrated* to detect.
> It is reported rather than removed.

**No lncRNA positive control was available**, because no consensus, broadly
replicated whole-blood lncRNA T2D signature exists to recover. The lncRNA arm
therefore has **no demonstrated sensitivity floor**: the smallest lncRNA signal
this pipeline would have detected cannot be stated.

## 9. The lncRNA conclusion is bounded by testability

Six facts, read together:

1. Of **984** lncRNAs measurable in ≥3 whole-blood cohorts, **745 (75.7%)** fall
   below the six-cohort coverage the directional-concordance procedure requires —
   so for three-quarters of the evaluable track that procedure **returns no verdict
   at all, by construction rather than by result**.
2. Only **94** are measurable across all seven cohorts, against 13,220
   protein-coding genes.
3. Expressed as retention through the cross-cohort intersection, **1.8% of lncRNAs
   survive against 40.7% of protein-coding genes**.
4. **No lncRNA positive control was available** (§8), so there is no demonstrated
   sensitivity floor.
5. One lncRNA (BAIAP2-DT) is moderately stable and one (GABPB1-AS1) is
   cohort-dependent; **neither is independently replicated**.
6. **A transcript that could not be evaluated is not a transcript shown to be
   irrelevant.**

> **The principal limitation of the lncRNA analysis is testability, not a
> demonstrated biological null.** The absence of a replicated lncRNA signature here
> should not be read as evidence that biologically relevant whole-blood lncRNA
> signals are absent.

## 10. Enrichment: a hypothesis, not independent replication

Against the 13,220 genes actually eligible in the meta-analysis, the 60
stability-filtered protein-coding genes are enriched for neutrophil/secretory-
granule components: *specific granule lumen* (**5 genes, 18.1-fold, BH 4.9×10⁻⁴**)
through Reactome *Neutrophil degranulation* (9 genes, 4.5-fold, BH 8.4×10⁻³). The
cluster survives excluding electronically inferred annotations and is driven
neither by a single gene nor by a single gene family.

> **This is not independent replication.** The set shares **two genes** with this
> study's own neutrophil positive control; removing them leaves **1 of 18** terms
> significant. It is also precisely what differing neutrophil fractions between
> cases and controls would produce — the confound §5 shows to be dominant. It is
> **hypothesis-generating**.

*Source: `results/revised/stage8/table_03_go_bp.csv`, `table_05_go_cc.csv`.*

## 11. Motif analysis: background-dependent and biologically unsupported

A promoter motif scan applying no background model returns **90 motif–gene
pairs**, with identical scores and positions.

For the 60-gene set, **44 motifs** are significant against dinucleotide-shuffled
DNA under the exact Poisson-binomial null and **none against 200 real promoters**.
Averaged over those 44, the observed hit fraction is 0.403 against a background
fraction of 0.382; over the whole 769-motif database, 0.100 against 0.101. Across
all five input sets the counts are 44 / 0 / 13 / 0 / 1 against shuffled DNA and
0 / 0 / 0 / 1 / 1 against real promoters.

> **The two backgrounds answer different questions and are not interchangeable.** A
> shuffle comparison detects that a promoter is not random DNA, which is true of
> any promoter. **No motif is enriched relative to real promoters**, and two of the
> four implicated transcription factors are effectively absent from whole blood
> (NR1H4 0.00 TPM, PPARA 0.71 TPM; both rank last of 54 GTEx tissues).
>
> **Motif occurrence establishes no transcription-factor or regulatory
> mechanism.**

*Source: `results/revised/stage9/motif_enrichment_results.tsv`,
`trackA_reproduction.tsv`.*

## 12. Literature panel assessment

Of the proposed three-lncRNA panel, two identifiers trace to real genes in an
independent cohort; the third is a study-specific StringTie novel-assembly
identifier and is **structurally unresolvable in any external dataset** — a
methodological observation that generalises beyond this panel. Transcript-level
resolution exists in only one cohort, which bounds the assessment.

---

## Main figures and tables

| | Title | Source file |
|---|---|---|
| Figure 1 | Cohort coverage is biotype-dependent | `results/revised/meta_analysis/figures/Fig_S6a_coverage_by_biotype.png` |
| Figure 2 | The published criterion returns no significant gene in any variant | `results/revised/meta_analysis/figures/Fig_S6e_criterion_variants.png` |
| Figure 3 | Removing one cohort reorders the results | `results/revised/stage7/figures/Fig_S7f_leave_one_out_stability.png` |
| Figure 4 | Simulated sensitivity, and false positives under the complete null | `results/revised/stage7/figures/Fig_S7a_sensitivity_and_null.png` |
| Figure 5 | FDR and the sensitivity trade-off under confounding | `results/revised/stage7/figures/Fig_S7b_confounding_tradeoff.png` |
| Figure 6 | Enrichment of the 60-gene set against the eligible background | `results/revised/stage8/figures/Fig_S8a_primary_enrichment_dotplot.png` |
| Figure 7 | Motif significance inverts according to the background used | `results/revised/stage9/figures/Fig_S9f_significance_by_background.png` |

Full legends — each written to stand alone — are in the manuscript,
[`manuscript_revised.md`](manuscript_revised.md), under *Figure legends*. Main and
supplementary tables are inventoried in
`results/revised/stage10/stage10_figure_table_audit.tsv`.

## Next

[`interpretation_and_limitations.md`](interpretation_and_limitations.md) — what
these results mean, and the fifteen limitations that qualify them.
