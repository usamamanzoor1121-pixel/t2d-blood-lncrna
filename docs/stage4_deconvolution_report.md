# Stage 4 report — cell-composition deconvolution and adjustment

Date: 2026-11-11. Addresses review item 3 ("No cell-composition control. Leukocyte
composition is the dominant confounder in whole blood and is itself altered in
T2D") and Phase 2 in full. **This stage produced the most consequential result of
the revision so far.**

---

## 1. Which deconvolution method, and why not the preferred one

The review's tier order (Phase 2.1) and what actually happened:

| Tier | Method | Outcome |
|---|---|---|
| 1 (preferred) | Custom CIBERSORTx matrix from a single-cell whole-blood atlas, ≥3 cells per type | **Blocked.** CIBERSORTx is reachable only as a web portal requiring a personal account and licence token this session cannot create; no Docker is installed for the container route. Documented in [`docs/decision_reports/cibersortx_access.md`](decision_reports/cibersortx_access.md). |
| 2 | xCell 2.0 with a custom reference | **Blocked.** xCell2 targets a much newer R/Bioconductor than the R 4.1.2 / Bioc 3.14 available here, and upgrading R in this WSL image needs privileges this session lacks. The install was attempted, failed, and the failure recorded rather than silently skipped. |
| — | **xCell v1.1.0** (what was used) | **Installed and run on all 8 cohorts.** Its 64-signature panel **includes Neutrophils** — precisely the deficiency the review objects to in LM22 ("Not LM22 or PBMC matrices (no neutrophils)"). |
| 3 (fallback) | LM22 + neutrophil surrogate (FCGR3B/CXCR2/CSF3R) | The **neutrophil surrogate half was implemented** and run as an independent, reference-free cross-check. LM22 itself was not used: xCell supersedes it here, and LM22's distribution is tied to CIBERSORT registration. |

Getting xCell installed required diagnosing a three-deep dependency failure that
had produced two silent dead ends: `GSVA` failed because CRAN's current `rsvd`
2.0.0 requires R ≥ 4.4.0 (resolved with the era-appropriate archived `rsvd` 1.0.5),
and `remotes::install_github()` failed with HTTP 401 because it sent a stale
GitHub PAT from this machine's credential store as authentication for a *public*
repo (resolved by fetching the tarball with curl, bypassing the GitHub API).
Recorded in `scripts/setup/install_rsvd_gsva_xcell.R`.

**Disclosure carried through every output**: xCell returns *enrichment scores*,
not proportions. They are used only within cohort (for PCA and as DE covariates),
never reported as cell fractions, and never compared across cohorts as absolute
values.

## 2. Composition differs between groups — but with no consistent direction

The reference-free neutrophil surrogate (`scripts/deconvolution/marker_based_scores.py`),
across the 7 whole-blood cohorts:

| Cohort | Cohen's d (T2D − Control) | p |
|---|---|---|
| GSE154881 | **−2.12** | 0.010 |
| GSE153315 | −0.81 | 0.066 |
| GSE114192 | −0.38 | 0.086 |
| GSE280402 | −0.24 | 0.644 |
| GSE181143 | −0.11 | 0.509 |
| GSE184050 | +0.12 | 0.644 |
| GSE221521 | **+0.40** | 0.050 |

5 cohorts lower in T2D, 2 higher; sign test p = 0.45. **There is no consistent
cross-cohort neutrophil signature of T2D in these data** — composition acts as a
*cohort-specific* confounder, not a shared disease effect. This conclusion rests
on signs only, so it is immune to the effect-size inflation discussed next.

**A correlation I checked and then declined to use.** Mean |Cohen's d| across
lineage panels correlates with the number of FDR-significant genes per cohort
(Spearman ρ = 0.761, p = 0.028) — superficially supporting "composition drives the
signal". But composition |d| is also strongly correlated with cohort size
(ρ = −0.874, p = 0.0045), because d is noisier at n = 5 per group. The apparent
relationship is therefore confounded and **cannot be read causally**; it is
reported here only to document that it was tested and set aside. The decisive
evidence is §4, which does not depend on it.

## 3. Adjustment was refused where it would have been invalid

The master instruction is explicit: "Do not apply an adjustment model when it is
underpowered or statistically unstable." PCA was run on each cohort's 64-cell-type
score matrix (xCell's 3 aggregate scores excluded, being composites of the other
64), and three checks were applied before any covariate was used
(`scripts/deconvolution/composition_pca.py`):

| Cohort | n | residual df with 2 PCs | max \|r(PC, condition)\| | R² of condition explained by PCs | Verdict |
|---|---|---|---|---|---|
| GSE181143 | 130 | 126 | 0.193 | 0.047 | **adjust** |
| GSE221521 | 124 | 120 | 0.187 | 0.039 | **adjust** |
| GSE114192 | 88 | 84 | 0.233 | 0.086 | **adjust** |
| GSE184050 | 58 | 54 | 0.153 | 0.024 | **adjust** |
| GSE153315 | 30 | 26 | 0.195 | 0.038 | **adjust** |
| GSE280402 | 16 | 12 | 0.358 | 0.235 | refuse — n < 20 |
| GSE185011 | 10 | 6 | 0.482 | 0.363 | refuse — n < 20; also PBMC |
| GSE154881 | 10 | 6 | **0.662** | **0.669** | refuse — n < 20, and the retained PCs explain **66.9%** of the condition indicator's variance |

GSE154881 is the instructive case. Its composition PCs absorb two-thirds of the
case/control contrast itself, so "adjusting" there would remove the effect under
test rather than a confounder — textbook over-correction. That it is also the
cohort with the largest composition differences (§2) and 3,649 DESeq2 "significant"
genes is the point: **in that cohort, composition and disease status are so
entangled that they cannot be separated at all.** That is a finding about the
cohort, not a result to adjust away.

## 4. The headline result: composition adjustment removes 75–98% of the signal

`~condition + PC1 + PC2` was run on the 5 qualifying cohorts. The gene universe is
**identical** between adjusted and unadjusted runs by construction (the filter
always uses the unadjusted design — an earlier version filtered against the
adjusted design and gave 22,677 vs 18,437 genes for GSE153315, which would have
made every gained/lost count partly a filter artefact). `identical_gene_universe`
is verified `True` for all 13 comparisons.

| Cohort | Method | Sig. before | Sig. after | Lost | % lost | Spearman log2FC |
|---|---|---|---|---|---|---|
| GSE114192 | DESeq2 | 2,880 | 454 | 2,459 | **85.4%** | 0.769 |
| GSE114192 | edgeR | 2,440 | 212 | 2,238 | **91.7%** | 0.775 |
| GSE114192 | limma-voom | 1,718 | 212 | 1,520 | **88.5%** | 0.786 |
| GSE153315 | DESeq2 | 835 | 290 | 629 | **75.3%** | 0.852 |
| GSE153315 | edgeR | 263 | 5 | 259 | **98.5%** | 0.880 |
| GSE221521 | edgeR | 41 | 2 | 39 | **95.1%** | 0.732 |
| GSE221521 | DESeq2 | 7 | 2 | 6 | 85.7% | 0.744 |
| GSE181143, GSE184050 | all | ≤1 | ≤3 | — | — | 0.42–0.82 |

By biotype, coding and non-coding separately as Phase 2.4 requires:

| Class | Genes | Sig. before | Sig. after | % lost |
|---|---|---|---|---|
| protein_coding | 156,910 | 7,177 | 972 | **88.0%** |
| lncRNA | 11,248 | 184 | 25 | **89.7%** |
| pseudogene | 9,322 | 150 | 32 | 82.0% |
| unannotated | 23,956 | 430 | 112 | 77.9% |
| lncRNA \| pseudogene (ambiguous) | 1,015 | 19 | 4 | 100.0% |

(Counts are summed over cohort × method comparisons, so a gene can appear more
than once; the percentages are the interpretable quantity.)

**Coding and non-coding genes are affected almost identically (88.0% vs 89.7%).**
Whatever is driving apparent differential expression in these cohorts is not
biotype-specific — which is itself informative for a paper framed as an lncRNA
extension.

## 5. The manuscript's named candidates, before and after

| Candidate | Class | Behaviour under adjustment |
|---|---|---|
| **ENSG00000261799** (manuscript's #1) | lncRNA, intergenic | log2FC shrinks **38%** in GSE114192, its only adequately-powered cohort (−0.352 → −0.219); p 1.2×10⁻⁵ → 6×10⁻⁴. Survives nominally, substantially attenuated. |
| **EPHA2** | protein_coding | Loses nominal significance in GSE221521 (p 0.018 → 0.109, log2FC shrinks 36%); shrinks 77% in GSE184050. Consistent with composition confounding. |
| **LAS1L** | protein_coding | Loses nominal significance in GSE221521 (p 0.035 → 0.232, shrinks 50%). |
| **GABPB1-AS1** | lncRNA, **antisense** | **Strengthens** under adjustment in 3 of 4 cohorts (GSE221521 p 0.032 → 0.016; GSE184050 p 0.128 → 0.038; GSE114192 p 0.202 → 0.097). The one named candidate that is not composition-driven. |
| **H2AFY** | unannotated (deprecated symbol — see Stage 3) | Strengthens in GSE153315 (p 0.042 → 0.0036), but this symbol is one half of a fragmented locus and must be harmonised with MACROH2A1 before any claim is made. |

**Interpretation guardrail** (written into the script output, not just here): a
candidate that loses significance after adjustment is evidence that its
association tracked a shift in leukocyte composition rather than a cell-intrinsic
T2D expression change. The converse does **not** hold — surviving adjustment does
not establish a T2D-specific effect, because xCell scores are estimated
enrichment rather than measured composition and residual confounding remains.
Neither direction is evidence about biology on its own. Note also that a
composition shift may itself be genuinely T2D-related; "population shift rather
than T2D-specific expression" (the review's own wording) is the correct framing,
not "artefact".

## 6. What this means for the paper

The original manuscript mentions cell composition only in Limitations. On this
evidence that is not defensible: composition adjustment removes **~85–90% of all
apparent differential expression** in the cohorts where it can be validly applied,
and does so equally for coding and non-coding genes. Conversely, it does **not**
overturn the headline null — the adjusted analysis still yields no cross-cohort
FDR-significant gene — so the revised paper's claim becomes considerably stronger
and better supported: not merely "no reproducible signal was found", but "no
reproducible signal was found, and most of the within-cohort signal that did exist
is attributable to leukocyte composition."

## 7. Reproducing this stage

```bash
Rscript scripts/setup/install_rsvd_gsva_xcell.R          # one-time
python3 scripts/deconvolution/marker_based_scores.py     # reference-free surrogate
Rscript scripts/deconvolution/run_xcell.R                # ~2 min, 8 cohorts
python3 scripts/deconvolution/composition_pca.py         # PCA + validity verdicts
bash   scripts/differential_expression/run_adjusted_and_unadjusted.sh
python3 scripts/deconvolution/compare_before_after_adjustment.py
```

## 8. Explicitly not done

- CIBERSORTx (tier 1) and xCell 2.0 (tier 2) — both blocked, both documented.
- LM22 — superseded here by xCell, which includes neutrophils.
- A composition-adjusted *cross-cohort meta-analysis*. That is Stage 6, and it is
  gated on the replication-criterion decision in
  [`docs/decision_reports/meta_analysis_coverage_bias.md`](decision_reports/meta_analysis_coverage_bias.md).
- Adjustment for GSE154881 / GSE185011 / GSE280402 — refused on stated statistical
  grounds, not omitted.
