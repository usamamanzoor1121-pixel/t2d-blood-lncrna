# Stage 2 report — four-method differential expression

Date: 2026-11-11. Addresses review item 2 ("Single DEG method and threshold") and
Phase 1.1 ("Four DEG approaches per cohort: DESeq2, edgeR, limma-voom, and
Welch's t-test on the same cleaned sample sets"). Every number below is computed
from files on disk by the scripts named; nothing is carried over from the original
manuscript.

## 1. What was built

`scripts/differential_expression/run_de_methods.R` runs, per cohort, every DE
method validly applicable to that cohort's actual data type, with three deliberate
design commitments:

- **Identical sample set** across methods within a cohort (the review's "on the
  same cleaned sample sets").
- **Identical gene universe** across methods within a cohort, so cross-method
  comparison and BH-FDR operate on the same gene set. Count cohorts use
  `edgeR::filterByExpr`; already-normalised cohorts use an explicit
  "non-zero in ≥ min(n_case, n_ctrl) samples" rule.
- **No method forced onto inappropriate input.** A cohort without raw counts gets
  no DESeq2/edgeR/voom run; the reason is written into that cohort's run manifest
  rather than silently omitted.

Software actually used (installed this session into the WSL user library, no sudo):
DESeq2 **1.34.0**, edgeR **3.36.0**, limma **3.50.3**, statmod 1.4.36,
matrixStats 0.61.0, under R 4.1.2 / Bioconductor 3.14.

Per-row provenance recorded in every output: method, cohort, n_case, n_ctrl,
n_genes_tested, data_type, normalisation, model formula, gene filter, software
version. Per-cohort manifests additionally record run times and every skipped
method with its reason.

## 2. Validation before use (review's AI-assistance condition 1)

`tests/test_welch_equivalence.R` proves the re-implemented Welch's t-test
reproduces the original Python/scipy pipeline. It deliberately applies the
*original's own* gene filter so the only thing differing between the two sides is
the arithmetic:

| Cohort | genes compared | max abs Δlog2FC | max abs Δp | r (log2FC) | r (p) |
|---|---|---|---|---|---|
| GSE154881 | 29,218 | 5.3×10⁻¹⁵ | 1.9×10⁻¹⁴ | 1.0000000 | 1.0000000 |
| GSE185011 | 36,422 | 3.6×10⁻¹⁵ | 1.3×10⁻¹⁴ | 1.0000000 | 1.0000000 |
| GSE153315 | 49,444 | 7.1×10⁻¹⁵ | 1.6×10⁻¹⁴ | 1.0000000 | 1.0000000 |
| GSE280402 | 49,519 | 5.3×10⁻¹⁵ | 2.7×10⁻¹⁴ | 1.0000000 | 1.0000000 |

Agreement is at floating-point noise level, and the gene counts compared
(29,218 / 36,422 / 49,444 / 49,519) match the original run logs
(`logs_meta_final.txt`) exactly. The new harness therefore reproduces the
published method before being used to compare anything against it.

## 3. Method eligibility, as actually executed

| Cohort | n (T2D/Ctrl) | data type | gene universe | methods run | methods skipped (reason recorded) |
|---|---|---|---|---|---|
| GSE221521 | 74/50 | raw counts | 17,095 / 59,471 | DESeq2, edgeR, limma-voom, Welch | — |
| GSE280402 | 8/8 | estimated (fractional) counts → rounded | 16,941 / 61,471 | DESeq2, edgeR, limma-voom, Welch | — |
| GSE154881 | 5/5 | raw counts | 12,267 / 59,431 | DESeq2, edgeR, limma-voom, Welch | — |
| GSE153315 | 20/10 | raw counts | 18,437 / 55,763 | DESeq2, edgeR, limma-voom, Welch | — |
| GSE185011 | 5/5 | FPKM (**PBMC**, see data-quality §3) | 28,095 / 39,896 | limma-trend, Welch | DESeq2, edgeR, limma-voom — no raw counts exist |
| GSE184050 | 25/33 | pre-normalised counts | 24,737 / 24,737 | limma-trend, Welch | DESeq2, edgeR, limma-voom — no raw counts exist |
| GSE181143 | 55/75 | raw counts | 10,970 / 38,633 | DESeq2, edgeR, limma-voom, Welch | — |
| GSE114192 | 52/36 | raw counts | 14,377 / 62,786 | DESeq2, edgeR, limma-voom, Welch | — |

26 DE result tables + 8 manifests, in
`results/revised/differential_expression/`.

## 4. Results: genes reaching padj < 0.05 *within* each cohort

| Cohort | DESeq2 | edgeR | limma-voom | limma-trend | Welch | best padj (method) |
|---|---|---|---|---|---|---|
| GSE221521 (74/50) | 7 | 41 | 0 | — | 0 | 1.7×10⁻⁵ (edgeR) |
| GSE280402 (8/8) | 1 | 0 | 0 | — | 0 | 6.1×10⁻⁵ (DESeq2) |
| GSE154881 (5/5) | **3,649** | **1,819** | **1,795** | — | 86 | 1.6×10⁻²¹ (DESeq2) |
| GSE153315 (20/10) | **835** | 263 | 0 | — | 0 | 1.6×10⁻⁹ (DESeq2) |
| GSE185011 (5/5) | — | — | — | 13 | 5 | 1.2×10⁻³ (limma-trend) |
| GSE184050 (25/33) | — | — | — | 0 | 0 | 0.32 (limma-trend) |
| GSE181143 (55/75) | 1 | 0 | 0 | — | 0 | 0.050 (DESeq2) |
| GSE114192 (52/36) | **2,880** | **2,440** | **1,718** | — | **2,896** | 7.8×10⁻⁶ (DESeq2) |

Totals summed across cohorts: DESeq2 7,373; edgeR 4,563; limma-voom 3,513;
Welch 2,987; limma-trend 13.

## 5. Findings

### 5.1 The per-cohort conclusion is method-dependent — but the effect estimates are not

Method choice changes the *inferential* answer dramatically (GSE153315: 835
significant genes by DESeq2, 0 by limma-voom and by Welch's), while the methods
largely agree on the *effects themselves*: within-cohort Spearman correlation of
log2 fold-change between method pairs runs 0.76–0.999 (median ≈ 0.89), and for the
two already-normalised cohorts limma-trend vs Welch's correlate at exactly 1.000
(expected — same values, same design, differing only in variance moderation).

The disagreement is therefore about **significance calibration at small n**, not
about biology. That is the precise, defensible form of the answer to review item 2,
and it is more informative than either "the null is robust" or "the null was a
method artefact."

### 5.2 DESeq2's small-n behaviour needs stating, not celebrating

DESeq2 calls 3,649 of 12,267 tested genes (**30% of the transcriptome**)
significant at padj < 0.05 in GSE154881 — a 5-vs-5 cohort. A 30%
differentially-expressed transcriptome is not a plausible T2D whole-blood effect.
The ordering seen here (DESeq2 > edgeR > limma-voom ≈ Welch's) matches the
well-documented tendency of NB-GLM methods toward anti-conservative FDR control at
very small replicate numbers, where dispersion is poorly estimated and a single
outlying sample can drive the fit. This must be reported as a **calibration
caveat**, not as recovered signal; the revised manuscript should not claim
DESeq2's counts as evidence of T2D biology in 5-vs-5 cohorts. (Stage 7's
simulation benchmarking will quantify this directly rather than leaving it as a
literature-based assertion.)

### 5.3 The manuscript's headline statistic was never a statement about within-cohort signal

The original pipeline applies Benjamini–Hochberg **only** to the cross-cohort
meta-analysis p-values (`02_meta_analysis_deg.py` calls `multipletests()` once, on
`pvalue_meta`). No per-cohort FDR was ever computed. So "0 of 39,541 genes reach
padj < 0.05" is a statement about the **meta-analysis**, and the manuscript is
silent on whether any individual cohort contains signal.

Computed now, on the original pipeline's own output and its own gene universe
(`scripts/meta_analysis/within_cohort_reproducibility.py`):

| Cohort | genes FDR-significant *within* cohort | % of tested |
|---|---|---|
| GSE114192 | **1,806** | 4.4% |
| GSE154881 | 21 | 0.07% |
| GSE185011 | 5 | 0.01% |
| GSE153315 | 3 | 0.01% |
| GSE181143, GSE184050, GSE221521, GSE280402 | 0 | 0% |

And the replication of that signal:

- Union of genes FDR-significant in **at least one** cohort: **1,830**
- Significant in exactly **one** cohort: **1,825 (99.7%)**
- Significant in exactly **two** cohorts: **5** (BAZ2A, B3GAT1, EIF1, WIPF1,
  DCAF7 — each tested in all 8 cohorts, so coverage is not the limiting factor)
- Significant in **three or more** cohorts: **0**

This is a materially stronger and more interesting statement than the current
abstract's. The dataset is not devoid of signal; it contains **abundant
cohort-specific signal that essentially never replicates** — 99.7% of it confined
to a single cohort. That is a quantitative, falsifiable version of exactly what
Tkachenko et al. reported qualitatively ("extremely low overlap between DEGs
identified in different studies"), and it directly serves the review's demand
(items 11, 15) for framing that neither overstates absence nor leads with a null.

### 5.4 The gene filter itself costs power

The same Welch's t-test on the same samples yields 86 significant genes in
GSE154881 under the revision's `filterByExpr` universe (12,267 genes) versus 21
under the original's "non-zero row sum" universe (29,218 genes); for GSE114192,
2,896 versus 1,806. Removing low-information genes before testing both reduces the
multiple-testing burden and drops noisy near-zero rows. The original's threshold
choice was never justified in the manuscript (review item 2: "no justification of
the threshold"), and it is measurably conservative. Both universes are reported
rather than one being presented as correct.

### 5.5 Where the one signal-bearing cohort's signal comes from is, so far, unexplained

GSE114192 carries essentially all the within-cohort signal. Three candidate
explanations were testable with data on hand:

- **Country/site confounding — tested and rejected.** GSE114192's analysed subset
  spans Romania (31) and South Africa (57); case/control status is independent of
  site (χ² = 0.01, df = 1, **p = 0.93**). Country does not explain the signal.
  (This test also uncovered a factual error in the manuscript's cohort
  description — see data-quality report §3.1.)
- **Age/sex confounding — untestable.** GEO publishes neither for this series.
- **Cell composition — not yet tested.** This is Stage 4's job and is the leading
  remaining candidate, consistent with the review's item 3 ("leukocyte composition
  is the dominant confounder in whole blood").

Separately, a suggestive pattern across the other cohorts: the two with the
largest case/control **age** gaps (GSE154881 +10.2 y, GSE153315 +8.0 y) are among
those yielding the most apparent signal, while the best-balanced cohort
(GSE184050, −1.3 y) yields none under any method. Suggestive only — n is small and
neither age gap is individually significant — but directly testable for GSE153315,
where age and sex are both adjustable (Stage 4).

## 6. What is explicitly **not** concluded yet

- Whether any of this survives cell-composition adjustment (Stage 4).
- Whether the meta-analysis is dominated by GSE114192 (Stage 7, leave-one-cohort-out).
- Whether the pipeline can detect a known signal at all (Stage 7, positive control).
- The true false-positive rate of DESeq2/edgeR at n = 5 in this data (Stage 7, simulation).
- Whether quality-selected signatures change the cross-cohort picture (Stage 5, Hobotnica).
- Anything about the biotype composition of these per-cohort hits (Stage 3 must
  attach GENCODE sub-biotype annotation first; review item 6 forbids biotype-blind
  reporting).

No revised cross-cohort meta-analysis has been run yet, and no claim about the
revised paper's conclusion is made here.

## 7. Reproducing this stage

```bash
# inside WSL, from the project root
Rscript scripts/setup/install_bioc.R                      # one-time, ~10 min
Rscript tests/test_welch_equivalence.R                    # must pass before trusting §4
bash   scripts/differential_expression/run_all_cohorts.sh # ~6 min, all 8 cohorts
python3 scripts/differential_expression/summarise_de_methods.py
python3 scripts/meta_analysis/within_cohort_reproducibility.py
python3 scripts/metadata/extract_cohort_covariates.py
```
