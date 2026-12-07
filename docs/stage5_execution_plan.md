# Stage 5 execution plan — Hobotnica signature-quality evaluation

Date: 2026-11-11. Written before implementation, per instruction. Supersedes
nothing; Stages 0–4 outputs are inputs here and are not modified.

## 0. State confirmed before planning

- Branch `scientific-revision-medvedeva`, clean tree (only the pre-existing
  untracked `PROJECT_CLEANUP/`), 5 commits: `408646c`, `11af195`, `fe0f588`,
  `cd0868e`, `1fe700d`.
- Inputs that exist and will be consumed, not recomputed:
  - `results/revised/differential_expression/<COHORT>__<method>__{unadj,adj-PC1+PC2}.csv.gz`
    (41 files + 13 manifests) — gene, log2FC, stat, pvalue, padj.
  - `results/revised/annotation/symbol_annotation_v44.csv.gz` — biotype,
    sub-biotype, ambiguity flags.
  - `results/revised/annotation/symbol_harmonisation_map.csv` — 936 resolved
    deprecated symbols, 5 ambiguous, 433 unresolved.
  - `results/revised/metadata/per_sample_covariates.csv` — age/sex where usable.
  - `results/revised/deconvolution/composition_adjustment_validity.csv` — which
    cohorts support composition adjustment.
  - `data/processed/<COHORT>_{expr,meta}.csv` — expression and labels.

## 1. Reference implementation: read, installed, validated

`lab-medvedeva/Hobotnica-main` cloned and read in full before any wrapper was
written. Installed as package `Hobotnica` 0.1.0 in the WSL R 4.1.2 library.
`tests/test_hobotnica_reference.R` passes all assertions and establishes:

- The package's own documented iris example reproduces (H = 0.9397).
- Perfect separation gives H = 1.000.
- **Chance-level H is 0.501 (sd 0.017), not 0.** The derivation
  E[H] = 1 − (N−M)/(2N−2M) = 0.5 is confirmed to within 3 Monte Carlo SEs. The
  package README's "close to null when the annotation is random" does **not**
  describe this code. Every interpretation in Stage 5 must therefore compare H
  against its own matched empirical null, never against 0.
- H is invariant to class-label names and to consistent sample reordering, but
  **not** to group-size imbalance (M depends on group sizes), so H is only
  comparable across analyses with the same class sizes — i.e. within cohort.
- Timing: 4.06 ms per (distance + H) at n = 124 samples, 200-gene signature.
- Three defects in the reference code, documented and not depended upon:
  `Hobot_distr` calls `Hobotnica(...)$total` on a numeric (stale, unexported);
  `Hobot_pval` returns `mean(null <= observed)`, the complement of a p-value
  (stale, unexported); `GenerateDistributionByPermutations` validates
  `length(signature)` though it has no `signature` argument (survives only
  because `methods::signature` exists as a function).

Only the exported `Hobotnica()` function is used for scoring. The package's
random-signature and permutation helpers are **not** used, because they fork
clusters, fix their own RNG handling, and cannot share a null across methods;
equivalent generation is implemented locally with explicit seeds and validated
against `Hobotnica()` itself.

## 2. Cohort scope (established decision, applied)

- **Primary analysis: 7 whole-blood cohorts** — GSE221521, GSE280402, GSE154881,
  GSE153315, GSE184050, GSE181143, GSE114192.
- **GSE185011 is excluded from the primary analysis** (PBMC, not whole blood) and
  run separately as an explicitly labelled PBMC sensitivity analysis. Never
  pooled with whole blood.
- GSE184050's GEO tissue field reads "peripheral blood"; retained as whole blood
  per the Stage 1 assessment, flagged in outputs.

## 3. Signatures to evaluate

For each cohort × method × model (`unadj`, and `adj-PC1+PC2` where Stage 4 judged
adjustment defensible):

- Lengths **N = 50, 100, 200, 500**, taken as the top-N genes by ascending
  `pvalue` (ties broken by larger |log2FC|, then by gene symbol, so the ordering
  is deterministic and seed-independent).
- Plus the **full padj < 0.05 set**, when it is non-empty and has ≥ 10 genes.
  Where it is empty, that is recorded as "no significant set" — not substituted.
- Methods: whichever ran for that cohort in Stage 2 (DESeq2, edgeR, limma-voom,
  limma-trend, Welch's), with ineligible method × cohort combinations carried
  through as explicit records rather than omitted.

## 4. Distance and scoring (pre-specified)

- Expression is the same normalisation used for DE: median-of-ratios then
  log2(x+1) for count cohorts; log2(x+1) only for already-normalised cohorts.
- **Primary distance: Euclidean on per-gene z-scored expression within cohort.**
  Z-scoring is computed once on the full matrix and is independent of which genes
  a signature selects, so it introduces no selection effect. Rationale:
  unscaled Euclidean on log2 expression is dominated by the few highest-variance
  genes, which would make H a function of signature composition rather than
  separation.
- **Sensitivity distances**: unscaled Euclidean, and 1 − Spearman correlation.
  Reported alongside, not used to choose a winner.
- H = `Hobotnica::Hobotnica(distance_matrix, labels)`, the published function,
  unmodified.

## 5. Empirical nulls

- **Primary null: random gene sets of matched length** (review Phase 3.2), drawn
  without replacement from that cohort's own eligible gene universe, with the
  identical distance + scoring pipeline. **100,000 draws** per (cohort, length,
  distance metric) — feasible given the measured 4 ms per draw, and the null is
  shared across methods because a matched-length random draw does not depend on
  which method produced the observed signature. Lengths arising only from a
  method's full-significant set get their own matched null.
- **Secondary null: label permutation** (the package's own notion), 10,000
  permutations per (cohort, method, length). This answers a different question —
  "does this signature separate *these* labels better than chance labelings?" —
  and is reported separately, never merged with the primary null.
- Empirical p = (1 + #{null ≥ observed}) / (1 + n_draws). This finite-sample
  correction means **no p-value is ever reported as 0**; the floor at 100,000
  draws is 1.0 × 10⁻⁵.
- Seeds: a single master seed (20261111) with a deterministic per-analysis
  derived seed, recorded in every output row so any null can be regenerated
  exactly.
- Adaptive escalation is unnecessary at 100,000 draws for the primary null and is
  therefore not implemented; the resolution floor is reported instead.

## 6. Multiple-testing correction

- Prespecified testing family: **all method × length combinations within one
  cohort, within one model, within one null type.** BH applied within that
  family, as Phase 3.2 specifies ("BH correction within cohort").
- Family sizes are reported so the correction is auditable.
- A second, stricter correction across all cohorts simultaneously is reported as
  a sensitivity column, not substituted for the prespecified one.

## 7. Pre-specified selection rule (Phase 3.3)

Among signatures with BH-adjusted empirical p < 0.05 **within that cohort**:
select the highest H-score; break ties by shorter signature length; then by
method name alphabetically (purely to make the rule deterministic). Record
method, length, H, empirical p, adjusted p. **If no signature qualifies, record
"no qualifying signature" — selection is never forced.**

## 8. Nested cross-validation (Phase 3.4)

The review's threshold is n ≥ 30 per group. Eligible: **GSE221521 (74/50),
GSE181143 (55/75), GSE114192 (52/36)**. Not eligible: GSE184050 (25/33 — the
case arm fails), GSE153315 (20/10), GSE280402 (8/8), GSE154881 (5/5), GSE185011
(5/5).

Design for eligible cohorts: 5-fold stratified outer CV; within each training
fold, derive the signature by re-running DE on **training samples only**; score H
on the **held-out** samples; matched random-gene-set null computed on the same
held-out samples. Report mean ± sd across folds. This removes the circularity of
scoring a signature on the samples that produced it.

For the 5 ineligible cohorts, signature selection is labelled **exploratory**,
and the report states explicitly that cross-cohort results are not independent
validation of a signature chosen on the same data.

To avoid duplicating DE logic, the CV script's in-fold DE is validated by
running it on the **full** sample set and checking it reproduces the committed
Stage 2 output for that cohort × method. Equivalence is asserted, not assumed.

## 9. Covariate negative controls (Phase 3.5)

For cohorts with usable metadata, H is computed for **sex** and for an
**age-category** label (median split within cohort) using the same signatures.
A disease signature that stratifies sex or age comparably well flags potential
confounding. Available in the whole-blood primary set: sex for GSE153315,
GSE184050, GSE181143 (70/130 samples); age for GSE154881, GSE153315, GSE184050.
Reported as a confounding indicator, explicitly not as proof of confounding.

## 10. Identifier harmonisation (established decision, applied)

Before any signature is evaluated, each cohort's gene identifiers are mapped to
the canonical namespace using the committed Stage 3 map: deprecated symbols →
current HGNC symbols; Ensembl-only loci retained but flagged `ensembl_only`
(they have no HGNC symbol, so they cannot be renamed — Stage 3 showed they exist
in only 3 cohorts and this is a coverage fact, not a mapping failure); ambiguous
and unresolved mappings retained and flagged, never guessed. Counts of eligible,
excluded and evaluated genes are reported per analysis.

## 11. Outputs

```
results/revised/hobotnica/
  hscores.csv                  one row per analysis, all H-scores + both nulls
  hscore_nulls_summary.csv     null distribution summaries (mean/sd/quantiles)
  selection.csv                the pre-specified selection outcome per cohort
  nested_cv.csv                held-out H-scores per fold
  covariate_controls.csv       sex / age-category H-scores
  gene_accounting.csv          eligible / excluded / evaluated gene counts
  run_manifest.json            seeds, versions, parameters, timings
  figures/                     publication-ready figures
docs/stage5_hobotnica_report.md
tests/test_hobotnica_reference.R        (done, passing)
tests/test_hobotnica_pipeline.R         (schema + null + seed-reproducibility tests)
```

## 12. Guardrails restated

- A high H-score is not a validated biomarker; it measures stratification only.
- No method is preferred because it scores best; all methods are reported.
- No threshold is tuned against the evaluation data.
- Negative and inconclusive outcomes are reported with the same prominence.
- H is compared only against its own matched null and only within cohort.
