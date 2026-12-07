# Statistical methods

Each procedure, what it is for, and what it does **not** establish. The manuscript
(`manuscript_revised.md`, §2) is the authoritative statement; this page is the
reader's guide to it.

## Per-cohort differential expression

Four methods where the data permit: **DESeq2**, **limma**, **edgeR**, and a
**Welch's t-test** path. Count-based methods require count matrices, which not
every series provides, so two cohorts support only two methods.

Running several methods is not a robustness flourish — **method dependence is one of
the quantities under measurement**. A gene significant under one method and not
another is a datum, not a discrepancy.

Standard errors are derived per cohort, and the derivation route is recorded per
gene in `results/revised/meta_analysis/se_derivation_accounting.csv`, because
different methods expose different quantities and the synthesis depends on them.

## Cross-cohort synthesis

Two procedures, reported side by side:

**The published Stouffer-with-concordance criterion**, in four variants:

| Variant | Correction | Statistic | Concordance gate |
|---|---|---|---|
| FE_global | global BH | fixed effect | no |
| FE_stratum | within coverage stratum | fixed effect | no |
| V1_V2_stouffer_global | global BH | Stouffer | no |
| V3_stouffer_stratum | within coverage stratum | Stouffer | no |
| V4_stouffer_stratum_conc | within coverage stratum | Stouffer | **yes** |

**Fixed-effect inverse-variance synthesis** — a more sensitive estimator, reported
as an alternative rather than a replacement.

**Why both.** The published criterion returns nothing; the more sensitive estimator
returns genes that then fail the stability test. Reporting only one would hide the
dependence the study is measuring.

**Coverage stratum.** Genes measurable in different numbers of cohorts are not
exchangeable. Correcting within stratum buys sensitivity; §"Simulation" below shows
what it costs.

## Genomic inflation

λ = 1.08, computed on the synthesis output.

**What it establishes:** the marginal p-value distribution is not globally inflated.

**What it does not establish:** false-discovery control. It is silent about whether
discoveries survive cohort-specific confounding. **Genomic inflation,
false-discovery control under confounding, and complete-null family-wise error are
three distinct properties**, and this study reports all three separately for exactly
that reason.

## Power and minimum detectable effect

Power against a genome-wide threshold, computed from the observed per-cohort group
sizes: **0.048 at d = 0.3** (1.20-fold), **0.678 at d = 0.5** (1.36-fold), 1.000 at
d = 0.8 (1.63-fold).

**Interpretation.** The null is uninformative below roughly 1.3-fold and
meaningfully constraining above roughly 1.6-fold. Several cohorts cannot detect
anything at genome-wide significance at any plausible effect size — at 5 vs 5 the
minimum detectable effect exceeds anything biologically plausible for this
phenotype.

## Simulation benchmarking of the criteria

**1,000 replicates** per scenario, parameterised from the observed per-cohort group
sizes and standard-error distributions. Eight scenarios, including
`A_complete_null` (no true effects) and `J_cohort_confounding` (cohort-specific
confounding). Deterministically seeded.

Reported with **95% Monte-Carlo confidence intervals**, which matters because they
are wide:

| Scenario | Quantity | Result |
|---|---|---|
| cohort confounding | FDR, fixed effect | 0.579 (0.161–0.852) |
| cohort confounding | FDR, Stouffer | 0.414 (0.082–0.834) |
| cohort confounding | FDR, concordance gate | 0.142 (0.011–0.579) |
| complete null | FWER, fixed effect — stratum vs global | 0.216 vs 0.064 |
| complete null | FWER, Stouffer — stratum vs global | 0.219 vs 0.051 |

**What this establishes.** The criteria differ measurably in error behaviour, and
correcting within coverage stratum raises family-wise error roughly fourfold under
a complete null. The directional-concordance gate is the best of the three under
confounding.

**What this does not establish.** **No criterion tested demonstrates
false-discovery control at a nominal 5% level.** The concordance gate's 0.142 point
estimate has a lower bound of 0.011 and an upper bound of 0.579 — the ordering of
the criteria is better supported than the values. And these are **properties of
the criteria under a known simulated truth, not findings about T2D**.

The gate also has a coverage cost: it cannot declare any gene measured in fewer
than six cohorts, excluding 745 of 984 evaluable lncRNAs (75.7%).

## Leave-one-cohort-out stability

The full analysis plus seven further analyses, each omitting one cohort. Three
**pre-specified** classes (definitions in
[`analytical_workflow.md`](analytical_workflow.md) §8, thresholds in
`stage7_design.md`, read at run time by the gate).

**What it establishes.** Whether a significant result depends on any single cohort.
Zero genes are *highly stable*; 60 distinct protein-coding genes and one lncRNA are
*moderately stable*.

**What it does not establish.** Replication. Surviving the removal of one cohort
from a pooled analysis is a far weaker property than being independently
rediscovered in data not used for selection. **Moderate stability is not
replication**, and the manuscript says so wherever the classes are mentioned.

## Cell-composition analysis

**xCell** enrichment scores, used as covariates (first two principal components of
the score matrix) in an adjusted model.

**What it establishes.** That 75–98% of within-cohort differential-expression
signal is attributable to between-group differences in inferred cell composition.

**What it does not establish.** Absolute cell proportions. **xCell returns
enrichment scores, not measured cell fractions**, and they must never be reported
as counts or percentages of cells. CIBERSORTx, which does estimate fractions, was
unavailable. Adjustment was **refused for three of eight cohorts** on stated
statistical grounds, so the adjusted model is not available everywhere.

## Signature-quality assessment

Hobotnica H-scores against matched and selection-aware nulls, plus nested
cross-validation and cross-cohort transfer.

**Critical calibration point.** A chance-level H-score on the installed
implementation is **~0.501, not 0**. H is therefore read only against its own
matched null, and only within a cohort.

**Dependence.** The 624 whole-blood unadjusted cross-cohort transfer rows span 42
ordered cohort pairs at ~14.9 rows per pair. **They are statistically dependent** —
the same signature and target cohort recur — so they are aggregated to pair level.
An exact binomial test treating them as 624 independent observations would be
invalid; it is not reported, and a test asserts its absence.

**Nested cross-validation** was possible in only three cohorts (n ≥ 30 per group).

## Enrichment testing

One-sided **hypergeometric** test, Benjamini–Hochberg within declared term
families, significance at BH < 0.05.

**Background choice is the methodological point.** The background is the **13,220
protein-coding genes actually evaluable in the meta-analysis**, not the whole
genome. A genome background would inflate enrichment by counting genes that could
never have been selected.

**Exploratory.** The result is not independent of this study's own positive
controls; a sensitivity grid reports what happens when the shared genes are removed
(1 of 18 terms remains significant).

## Motif enrichment

Exact **Poisson-binomial** null for per-promoter hit probabilities, Benjamini–
Hochberg across all 769 HOCOMOCO v11 motifs within each gene set and background.

**Two backgrounds, and they are not interchangeable:**

- **dinucleotide-preserving shuffles** of the same promoters — detects that a
  promoter is not random DNA, which is true of any promoter;
- **200 real promoters** of whole-blood-expressed genes — the comparison that can
  distinguish this gene set from promoters generally.

44 motifs are significant against shuffles; **none against real promoters**.

**What this does not establish.** Any transcription-factor binding, regulatory
relationship or mechanism. Sequence-level motif occurrence is not evidence of
regulation, and a motif for a factor not expressed in blood cannot support a claim
about blood.

## Multiple-testing correction, summarised

| Analysis | Correction |
|---|---|
| cross-cohort synthesis | Benjamini–Hochberg, global **and** within coverage stratum, both reported |
| enrichment | Benjamini–Hochberg within declared term families |
| motif enrichment | Benjamini–Hochberg across all 769 motifs, per gene set and background |
| transfer | BH within target cohort; pair-level aggregation for the dependence |
