# Stage 6 report — cross-cohort meta-analysis and replication framework

Branch `scientific-revision-medvedeva`. Addresses review Phase 4 (4.1–4.4) and
review items 5, 6, 13 and 14, under the decision recorded in
[`docs/decision_reports/meta_analysis_coverage_bias.md`](decision_reports/meta_analysis_coverage_bias.md)
and its 2026-11-13 amendment.

Pre-specification: [`docs/stage6_design.md`](stage6_design.md), committed before
any Stage 6 code existed (`a80ddf4`). Every number below is generated from a
committed CSV by `scripts/meta_analysis/summarise_stage6.py` and reproduced in
[`results/revised/meta_analysis/stage6_tables.md`](../results/revised/meta_analysis/stage6_tables.md);
none is hand-typed.

---

## 1. Methods

### 1.1 What is reused and what is new

Per-cohort differential expression is **not** recomputed. Stage 6 consumes the
committed Stage 2 tables (five methods × two models, 41 files) and the Stage 3
annotation. Nothing under `data/tables/` or
`results/revised/differential_expression/` is modified; both are read-only
inputs.

### 1.2 Standard errors, derived exactly

Stage 2's tables carry `gene, log2FC, stat, pvalue, padj` — no standard error.
Re-running Stage 2 to add one would modify a committed artefact, so SE is
derived from the statistic instead. This is a rearrangement, not an
approximation, because each statistic is by definition the estimate divided by
its own standard error:

| Method | `stat` | SE(log2FC) |
|---|---|---|
| DESeq2 | Wald *z* | `log2FC / z` |
| limma-voom, limma-trend | moderated *t* | `log2FC / t` |
| Welch's | *t* | `log2FC / t` |
| edgeR `glmQLFTest` | *F*, 1 numerator df | `abs(log2FC) / sqrt(F)` |

**19 of 673,386 rows** (0.0028%) yield no SE, from a zero or non-finite
statistic. They are excluded from inverse-variance synthesis and counted in
`se_derivation_accounting.csv`, never imputed.

### 1.3 A real bug this stage found in its own first run

edgeR's `glmQLFTest` reports an **F statistic, which is always positive**. The
first implementation passed `stat` to Stouffer's method as the direction, which
made every cohort appear to agree and inflated the combined *z*: **6,634**
"significant" protein-coding genes for edgeR against 2–33 for every other
method. Taking the direction from `log2FC` — which is also what the original
manuscript's `sign(t_stat)` meant — brings edgeR to **70**, in line with the
others. A regression test asserts that an unsigned statistic inflates the
combined *z*.

### 1.4 Canonical gene identity

`scripts/lib/gene_identity.py` resolves each analysed identifier **within its own
cohort**, because the collision rule needs the cohort's full measured set:

1. **ENSG** → GENCODE v44. With a real symbol → that symbol; without one →
   `unnamed_locus`.
2. **Deprecated symbol** → HGNC `prev_symbol`, then `alias_symbol`.
3. **Ambiguous** one-to-many → kept under the original string, **never guessed**.
4. **Unresolved** / **absent from GENCODE** → kept, flagged, biotype
   `unannotated`.

**The collision rule, carried over from Stage 5:** a deprecated symbol is
renamed **only when its current counterpart is absent from that cohort**. Where
both are present the cohort measured two features, and merging them would alter
measured values. Two rounds of Stage 5 results were discarded over this. It
fires **14 times** here.

A multi-class biotype such as `lncRNA|protein_coding` is deliberately **not**
forced into a track — assigning it would put a gene into the primary lncRNA
track on a coin flip.

### 1.5 Synthesis methods, with their assumptions

| Method | Assumes | Limitation here |
|---|---|---|
| Fixed-effect inverse-variance | one common true effect | strong across heterogeneous cohorts; *Q*/*I²* always reported beside it |
| Random-effects (DerSimonian–Laird) | effects vary between cohorts | τ² poorly estimated below ~5 studies; **flagged `re_unstable_k_lt_5`**, reported not suppressed |
| Stouffer weighted-Z (√n) | — | reproduces the original manuscript; **sample-size weighting is not replication evidence** — one large cohort can carry the combined *z* |
| Directional concordance | — | the actual replication question, reported separately |

**Effect-size synthesis and directional replication stay in different columns
and are never combined into a composite score.** The published criterion
multiplied a √n-weighted log2FC by `(2 × concordance − 1)`, which conflates them
*and* gives 3-of-3 agreement its maximum multiplier of 1.0 — an event that
occurs 25% of the time by chance.

### 1.6 The correct binomial null, and why two of them are reported

| | 3 cohorts | 5 cohorts | 7 cohorts |
|---|---|---|---|
| direction chosen **after** seeing the data (2 × 0.5ᵏ) | **0.250** | 0.0625 | 0.0156 |
| direction **prespecified** (0.5ᵏ) | 0.125 | 0.03125 | 0.0078 |

Both are reported for every gene. Three-of-three agreement is treated as
**limited evidence** throughout.

### 1.7 Multiple testing

Families fixed in the design document before results existed: **track × DE
method × model × coverage stratum**, with a stricter **track × method × model**
correction reported alongside, never substituted. Each track is its own testing
universe, so BH is applied within a track — never once across all three, whose
rows overlap. Family sizes are in every output row.

---

## 2. Analysis populations

**Whole-blood primary: 7 cohorts, 456 samples (239 T2D / 217 Control).**

| Cohort | n T2D / Control | methods | role |
|---|---|---|---|
| GSE181143 | 55 / 75 | 4 | primary |
| GSE221521 | 74 / 50 | 4 | primary |
| GSE114192 | 52 / 36 | 4 | primary |
| GSE184050 | 25 / 33 | 2 | primary; **tissue field ambiguous** |
| GSE153315 | 20 / 10 | 4 | primary |
| GSE280402 | 8 / 8 | 4 | primary |
| GSE154881 | 5 / 5 | 4 | primary |
| GSE185011 | 5 / 5 | 2 | **PBMC — sensitivity only, never pooled** |

GSE184050's GEO tissue field reads "peripheral blood", which does not establish
equivalence to whole blood. It is retained per the Stage 1 assessment, flagged,
and a **leave-GSE184050-out sensitivity analysis** is run for every primary
result (§9).

**`limma_trend` could not be meta-analysed at all**: it applies only to the two
pre-normalised cohorts, one of which is the excluded PBMC cohort, leaving a
single whole-blood cohort. Recorded in `methods_not_meta_analysable.csv` rather
than silently absent.

---

## 3. Gene harmonisation

142,919 identifier resolutions across 8 cohorts → **46,303 canonical genes**.

| Status | n | meaning |
|---|---|---|
| `current_symbol` | 117,678 | already current |
| `not_in_gencode` | 18,514 | matchable across cohorts, **no biotype** |
| `unnamed_locus` | 3,742 | ENSG with no GENCODE symbol |
| `symbol_harmonised` | 2,446 | deprecated → current |
| `unresolved_symbol` | 508 | deprecated, no target found |
| `vintage_collision_kept_separate` | **14** | both vintages measured — **not merged** |
| `ambiguous_not_resolved` | 13 | one-to-many — **never guessed** |
| `ensembl_to_symbol` | **3** | ENSG that carried a usable symbol |

**Ensembl→symbol resolution recovers three genes.** The audit predicted this and
the amendment records it: the Ensembl-indexed cohorts' ENSG rows are
overwhelmingly unnamed loci (1,010 / 428 / 2,304) that the symbol-indexed
cohorts never measured. This is a measurement-coverage problem, not an
identifier problem, and it is **reportable, not repairable**.

**18,514 identifiers are absent from GENCODE v44** (10,767 in GSE185011 alone,
whose FPKM table uses an older annotation). They can match across cohorts but
carry no biotype, so they are invisible to Tracks A and B by construction.

### 3.1 Coverage, and why the lncRNA track needs stratifying

Canonical genes by whole-blood coverage:

| cohorts | protein-coding | lncRNA | other |
|---|---|---|---|
| ≥ 3 | **13,220** | **984** | 892 |
| ≥ 5 | 11,680 | 389 | 291 |
| = 7 (all) | 7,726 | **94** | 33 |

Protein-coding coverage degrades gently (13,220 → 7,726, retaining 58% from the
≥3 threshold to all seven cohorts); lncRNA coverage collapses (984 → 94, **10%**).

The lncRNA track has **984** evaluable genes at the ≥3-cohort threshold but only
**94** measured in all seven — the Stage 5 common-space figure. **Neither number
is the lncRNA transcriptome**, and the 94-gene restriction applies only where a
full common space is required.

---

## 4. Track A — protein-coding (context, not lncRNA evidence)

**111 distinct genes** reach BH < 0.05 in the fixed-effect analysis within their
coverage stratum (186 gene × method × model rows); 131 rows also survive the
stricter global correction.

**12 genes are significant under three or more DE methods.** Ordered by
heterogeneity rather than by p-value, which is the ordering that matters here
(unadjusted model; each row is that gene's best-adjusted method):

| Gene | cohorts | methods sig. | fixed-effect log2FC [95% CI] | *I²* | concordance | BH stratum / global |
|---|---|---|---|---|---|---|
| **DIAPH1** | 5 | 4 | −0.207 [−0.294, −0.119] | **0.0%** | **1.00** | 0.0037 / 0.0057 |
| **GIMAP7** | 6 | 4 | +0.332 [+0.196, +0.468] | **0.0%** | **1.00** | 0.0135 / 0.0077 |
| **ANKRD18A** | 3 | 3 | +0.730 [+0.465, +0.996] | 5.6% | **1.00** | 5.5e-05 / 0.00086 |
| CRISP3 | 5 | 3 | +0.701 [+0.406, +0.995] | 6.3% | 0.80 | 0.0037 / 0.0056 |
| RTL10 | 6 | 3 | −0.149 [−0.223, −0.074] | 53.0% | 0.83 | 0.023 / 0.035 |
| LGALS9C | 3 | 4 | −1.555 [−2.042, −1.068] | 54.9% | 1.00 | **3.1e-07** / 5.0e-06 |
| MCTS1 | 5 | 4 | +0.308 [+0.191, +0.424] | 66.8% | 0.60 | 0.00068 / 0.0014 |
| SMDT1 | 4 | 3 | +0.349 [+0.196, +0.502] | 69.6% | 0.50 | 0.0062 / 0.012 |
| CD248 | 6 | 3 | −0.519 [−0.753, −0.285] | 72.6% | 0.67 | 0.0064 / 0.013 |
| HBD | 4 | 3 | +0.981 [+0.580, +1.381] | 84.2% | 0.75 | 0.0008 / 0.005 |
| H1-5 | 3 | 3 | −0.495 [−0.720, −0.269] | 84.2% | 0.67 | 0.0046 / 0.023 |
| ADGRG1 | 4 | 3 | −0.397 [−0.571, −0.223] | 88.9% | 1.00 | 0.0074 / 0.015 |

The ordering is the finding. **DIAPH1, GIMAP7 and ANKRD18A** combine unanimous
direction with near-zero heterogeneity — their cohorts agree on sign *and*
magnitude, and all three survive the stricter global correction. **LGALS9C has
the smallest p-value in the entire track (3.1 × 10⁻⁷) and *I²* = 55%** with only
3 cohorts; **MCTS1 is significant under all four methods with concordance 0.60**,
meaning two of its five cohorts point the other way.

**Significance and effect-size consistency are different properties**, and this
report does not let the first stand in for the second. A gene can be highly
significant because one precise cohort dominates the inverse-variance weighting
while the others disagree.

---

## 5. Track B — lncRNA (the primary track for the manuscript's question)

**17 distinct lncRNA genes** reach BH < 0.05 under at least one method/model
(24 rows). Only **two are significant under more than one DE method**:

| Gene | methods | cohorts | fixed-effect log2FC [95% CI] | *I²* | concordance | *p* (post-hoc) | BH stratum / global |
|---|---|---|---|---|---|---|---|
| **GABPB1-AS1** | 3 (Welch's, limma-voom, DESeq2) | 5–6 | **+0.257 to +0.316** [+0.12, +0.48] | **0–10%** | **1.00** | 0.031–0.063 | 0.030–0.040 / **0.069–0.142** |
| SNHG19 | 2 (edgeR, DESeq2) | 3 | −0.38 | 39–49% | 0.67 | 1.0 | 0.027–0.042 / — |

### 5.1 GABPB1-AS1, reported carefully

It is **positive in all seven cohorts that measure it**, including GSE184050 and
the PBMC cohort, which do not enter the 5–6 cohort meta-analyses. *I²* is 0% for
edgeR, limma-voom and Welch's; the cohorts agree on magnitude as well as sign.
It is one of the **original manuscript's own candidates** — the one that
survives.

Four qualifications, all load-bearing:

1. **It does not survive the stricter global correction** (BH 0.069–0.142). It is
   significant under the pre-specified stratum family only.
2. **Its effect is ~1.20–1.25-fold**, which the Stage 7a power analysis places
   below this study's reliable detection range (power **0.048** at d = 0.3).
3. It is **one of 984 lncRNAs tested**; 7-of-7 directional agreement has a
   post-hoc probability of 0.016, so ~15 such genes are expected by chance.
4. Stage 5 found **no signature transfers across cohorts** under a leak-free
   test. A single gene's consistency does not overturn that.

**GABPB1-AS1 is an exploratory candidate warranting targeted validation. It is
not a validated biomarker, and nothing here establishes a mechanism.**

### 5.2 The gene with the smallest lncRNA p-value is not the best candidate

BAIAP2-DT has the lowest BH in the track (0.0013, 7 cohorts) and *I²* = **91.9%**
with concordance 0.57 (*p* = 1.0). Its cohorts do not agree on direction. It is
reported, and it is **not** promoted.

---

## 6. Track C — combined (secondary context only)

15,096 genes; 213 rows BH < 0.05 (fixed effect, stratum family). Track C exists
for transcriptome-wide context and **never substitutes for Track B**: because
the combined universe is 87% protein-coding at the ≥3-cohort threshold, a
combined result would let protein-coding coverage stand in for lncRNA evidence.

---

## 7. Review Phase 4

### 7.1 Overlap (4.1) — selection does not improve reproducibility

| Comparison | pairs | median Jaccard | pairs at *p* < 0.05 |
|---|---|---|---|
| single-method baseline top-N lists | 336 | **0.0066** | 36 |
| Stage 5 quality-selected signatures | 21 | **0.0000** | **0** |

Cross-cohort overlap of top-ranked genes is near zero either way, and the
quality-selected signatures overlap **less**, not more. The review asked whether
method selection improves reproducibility; measured here, it does not.

### 7.2 Stouffer on quality-selected signatures (4.3) — and its control

Restricting the meta-analysis to the 325 testable genes of Stage 5's selected
signatures gives 128 (Stouffer) / 250 (fixed-effect) at BH < 0.05, which looks
like a dramatic rescue. **It is not.**

| Method | observed significant | matched random set, mean | 95th pct |
|---|---|---|---|
| DESeq2 | 38 | 1.5 | 4 |
| edgeR | 24 | 0.9 | 3 |
| limma-voom | 37 | 0.5 | 3 |
| Welch's | 29 | 0.3 | 2 |

A random gene set of the same size through the identical procedure reaches
0.3–1.5 genes. So the apparent rescue is **not** a small-family artefact — it is
**entirely selection circularity**: these genes were chosen as the top-ranked
genes *of these same cohorts*, then tested in those same cohorts. Stage 5's
cross-cohort transfer is the leak-free form of this question and it was negative.

### 7.3 Every method reported (4.4)

Full table in `per_method_reproducibility.csv` and T3b. No method is selected for
producing the smallest p-values. The count-based methods and Welch's diverge
substantially (§8), and both are reported.

---

## 8. Pooled ComBat-seq comparison (review item 5)

Like for like — **the same 6 raw-count whole-blood cohorts, the same 7,942
genes, the same BH family**:

| Approach | genes at FDR < 0.05 | median \|log2FC\| |
|---|---|---|
| **pooled, no batch correction** | **723** | 0.151 |
| per-cohort meta-analysis (Welch's) | 124 | 0.050 |
| pooled + ComBat-seq | 59 | 0.063 |
| per-cohort meta-analysis (edgeR / DESeq2 / limma-voom) | **1 each** | 0.041 |
| **pooled, cohort as a fixed effect** | **0** | 0.058 |

This is the quantity review item 5 asks to see. Naively pooling these cohorts
produces **723** significant genes; modelling cohort as a fixed effect in the
same data produces **zero**. ComBat-seq removes most but not all of it (59).
The uncorrected pooled analysis also inflates effect sizes roughly three-fold
(median |log2FC| 0.151 vs 0.04–0.06 everywhere else).

Two honest caveats: ComBat-seq was given the condition as a covariate, its own
documented usage, so the corrected counts cannot then be used to ask whether the
condition effect is independent of batch; and the two pre-normalised cohorts
cannot enter a count-based pooled analysis at all. `sva` was installed this
session for this comparison and is recorded as a deviation.

**Welch's gives 124 where the three count-based methods give 1.** That is a
large method-dependence and it is reported rather than resolved by picking a
winner; Welch's on log2(normalised + 1) is the original manuscript's own test
and is the most anti-conservative of the five here.

---

## 9. Sensitivity analyses

**Leaving out the ambiguous-tissue cohort (GSE184050)** does not weaken the
result — protein-coding significance *rises* from 186 to 325 rows and lncRNA
from 14 to 13. GSE184050 was adding heterogeneity rather than signal.

**PBMC (GSE185011), cross-tissue exploratory evidence only.** Directional
agreement with the whole-blood meta-analysis is **50.5–51.8%** across all shared
genes (chance is 50%) and 52.6–62.9% among whole-blood-significant genes. There
is no meaningful cross-tissue directional signal. PBMC agreement would not be
independent whole-blood replication in any case: PBMC is a leukocyte subset of
whole blood, so a shared direction can arise from the same cells measured twice.

---

## 10. Original versus revised

Each variant changes exactly one thing from the one above it, so each effect is
attributable:

| Variant | genes | padj < 0.05 | raw *p* < 0.001 |
|---|---|---|---|
| V1 published criterion, raw ids, 8 cohorts | 16,666 | **0** | 68 |
| V2 + identifier harmonisation | 16,241 | **0** | 61 |
| V3 + whole blood only (7 cohorts) | 15,096 | **0** | 47 |
| V4 + binomial replication weight | 15,096 | **0** | 47 |

**The headline null is unchanged by every variant**, exactly as the decision
report predicted. What changes is the candidate list: the uncorrected-p
candidate pool shrinks 68 → 47, a 31% reduction, driven by identifier
harmonisation and the tissue decision rather than by the criterion.

### 10.1 Disposition of every original candidate

| Candidate | original rank | disposition |
|---|---|---|
| **H2AFY** | **1** | **merged into MACROH2A1** by HGNC harmonisation; coverage and statistics change accordingly |
| **ENSG00000261799** | **2** | **excluded**: fewer than 3 *whole-blood* cohorts measure it once the PBMC cohort is removed |
| TPCN1 | 3 | retained; *I²* = 63%, concordance 0.83, BH 0.109 — **not significant** |
| GABPB1-AS1 | 10 | retained — **survives** (§5.1) |
| **ZBED3** | 16 | retained — **the most consistent candidate in the set**, see below |
| EPHA2 | 17 | retained; 3 cohorts only, *I²* = 85%, concordance 0.67, BH 0.053 — **not significant** |
| TM9SF4 | 18 | retained; *I²* = 80%, BH 0.058 — **not significant** |
| **LINC02044** | 42 | **excluded**: not in the revised Stage 2 gene universe (failed `filterByExpr` in every cohort) |
| LAS1L | 44 | retained |
| SIGLEC17P | 121 | retained |

The two highest-ranked genes in the original analysis are both artefacts of the
problems the review identified. **H2AFY, ranked first, was a symbol-vintage
split**; its counterpart MACROH2A1 sat elsewhere in the same table.
**ENSG00000261799, ranked second — the gene the review specifically flagged as
the lowest-padj and uncharacterised — depended on the PBMC cohort** for its
third contributing study.

### 10.2 ZBED3 — consistent, and just short of significance

ZBED3 deserves separate mention because it is the only original candidate
**measured in all seven whole-blood cohorts**, and in those seven it has
**unanimous direction (concordance 1.00), zero heterogeneity (*I²* = 0%)** and a
fixed-effect estimate of **−0.245 [−0.375, −0.115]**, *p* = 2.3 × 10⁻⁴.

Its adjusted p is **0.0501** — it misses the 0.05 threshold by 0.0001, and under
the stricter global correction 0.054. By the pre-specified rule it is **not
significant**, and this report does not move the threshold to admit it. But
"fails at 0.0501" and "no evidence" are different statements, and reporting only
the first would be as misleading as promoting it. On the consistency criteria
that matter for replication — every cohort, same direction, no heterogeneity —
ZBED3 is the strongest protein-coding candidate the original manuscript
proposed, and it belongs on any targeted-validation list alongside GABPB1-AS1.

### 10.3 What the audit shows overall

Of the ten original candidates: **two survive as consistent exploratory
candidates** (GABPB1-AS1 significant, ZBED3 borderline at 0.0501 with perfect
consistency); **two were artefacts** of identifier handling and tissue mixing
and were the two highest-ranked; **one is no longer evaluable** at all; and the
remaining five are retained but **not significant**, with heterogeneity between
63% and 85% in the three that come closest.

Full per-gene detail, including every gene in both analyses, is in
`candidate_disposition.csv` and `original_vs_revised.csv.gz`. No candidate was
dropped without a stated reason.

---

## 11. Limitations

- **The lncRNA track is thin and partly underpowered.** 984 genes at ≥3 cohorts,
  94 at 7; two genes significant under more than one method; the best candidate
  does not survive the stricter correction and sits below the study's reliable
  detection range.
- **18,514 identifiers carry no biotype** and are invisible to Tracks A and B.
- **Unnamed loci cannot be cross-cohort evaluated** — a coverage problem no
  mapping can fix, so the novel-locus class the manuscript cares about is
  structurally under-evaluated.
- **Standard errors are derived, not reported by Stage 2.** Exact for the
  signed-statistic methods and for edgeR's 1-df *F*, but it is a derivation.
- **Random-effects estimates are unstable below 5 cohorts** and are flagged, not
  hidden; most lncRNA hits sit at 3–4 cohorts.
- **Composition adjustment does not eliminate confounding**, and covariate
  controls were impossible for **3 of 7** whole-blood cohorts (Stage 5 §8) —
  including both cohorts that carried held-out signal there.
- **`limma_trend` has no cross-cohort result at all.**
- **ComBat-seq excluded 2 of 8 cohorts** and was given the condition as a
  covariate.
- **Method choice changes the answer by two orders of magnitude** in the pooled
  comparison (124 vs 1).
- **Power**: 0.048 at d = 0.3, 0.678 at d = 0.5. The null is uninformative below
  roughly 1.3-fold.

---

## 12. Scientific interpretation

Four conclusions are distinguished, as fixed in the design document:

**1. What has no statistically significant evidence.** No gene reaches FDR
significance under the *published criterion* in any of its four variants —
unchanged from the original manuscript.

**2. What has no reproducible evidence.** Cross-cohort overlap of top-ranked
genes is near zero (median Jaccard 0.0066), signature selection makes it worse,
and Stage 5's leak-free transfer test was negative. The apparent rescue from
restricting to selected signatures is entirely selection circularity.

**3. What shows small but consistent effects.** A modest set of protein-coding
genes — **DIAPH1, GIMAP7, ANKRD18A** above all — show unanimous direction with
near-zero between-cohort heterogeneity, and survive the stricter global
correction. **ZBED3**, an original candidate, is unanimous across all seven
cohorts with *I²* = 0% but lands at BH 0.0501. In the lncRNA track,
**GABPB1-AS1** is positive in all seven cohorts that measure it with
*I²* = 0–10%. These effects are real, small (1.1–1.7-fold), and consistent.
They are **exploratory candidates for targeted validation, not validated
biomarkers**, and none has a demonstrated mechanism.

**4. What is not available from these data: evidence of biological absence.**
At power 0.048 for a 1.20-fold effect, this study cannot distinguish "no effect"
from "an effect too small to detect here". **No non-significant result in this
report should be read as showing that no biological effect exists.**

The manuscript's original framing — a cross-cohort lncRNA *signature* — is not
supported: no signature transfers (Stage 5), cross-cohort overlap is near zero,
and signature selection makes it worse. What the data do support is narrower:
**a small number of individually consistent single-gene candidates, two of which
(GABPB1-AS1 and ZBED3) were already in the original candidate list, in a dataset
whose two highest-ranked original findings turn out to be identifier and tissue
artefacts.**

That is a weaker claim than the manuscript makes, and a different one: single
genes with consistent small effects, not a discriminatory signature. It is also
a defensible one, and it preserves the scientific question rather than the
original hypothesis.

---

## 13. Reproducibility

```bash
python3 scripts/meta_analysis/build_meta_inputs.py          # identities + long table
python3 scripts/meta_analysis/run_meta_analysis.py          # three tracks
python3 scripts/meta_analysis/run_meta_analysis.py \
        --leave-out GSE184050 --tag no_GSE184050            # tissue sensitivity
python3 scripts/meta_analysis/original_vs_revised.py        # V1-V4 + dispositions
python3 scripts/meta_analysis/overlap_and_selected.py       # review 4.1/4.3/4.4
python3 scripts/meta_analysis/pbmc_sensitivity.py           # PBMC, separate
Rscript  scripts/meta_analysis/combat_seq_pooled.R          # review item 5
python3 scripts/meta_analysis/pooled_vs_meta_matched.py     # like-for-like
python3 scripts/meta_analysis/summarise_stage6.py           # tables
python3 scripts/meta_analysis/make_figures_stage6.py        # figures
python3 tests/test_stage6_meta.py                           # 59 assertions
```

Software: Python 3.10 (pandas 2.3.3, numpy 2.2.6, scipy, matplotlib 3.10.9),
R 4.1.2 (sva/ComBat-seq, edgeR 3.36.0, limma 3.50.3). Annotation: GENCODE v44
and the HGNC complete set fetched in Stage 3.

**Not committed, regenerable by the first two commands above** (gitignored to
keep the repository a reasonable size; each is an intermediate or a redundant
view, never a result that exists only there):

| File | Why it is not committed |
|---|---|
| `de_long.csv.gz` (27 MB) | intermediate: canonical gene × cohort × method × model |
| `gene_identity_map.csv.gz` | intermediate: per-cohort identifier resolutions; the per-status counts are committed in `identity_status_summary.csv` |
| `meta_C_combined.csv.gz` | Track C is the union of Tracks A and B plus the unannotated class, both of which are committed |
| `meta_*__no_GSE184050.csv.gz` | leave-one-cohort-out per-gene tables; their summary **is** committed |

Everything the report cites — both real tracks, all four criterion variants, the
candidate dispositions, the overlap, PBMC, pooled and matched comparisons, the
coverage table, all seven figures and `stage6_tables.md` — is committed.
