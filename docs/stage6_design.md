# Stage 6 design — cross-cohort meta-analysis and replication framework

Branch `scientific-revision-medvedeva`. Written **before** implementation, per
[`docs/revision_protocol.md`](revision_protocol.md) §A3. Nothing in this document
is edited after results exist; changes are recorded as deviations in Part B of
the protocol.

Addresses review Phase 4 (4.1–4.4), review items 5, 6, 13 and 14, and the
decision recorded in
[`docs/decision_reports/meta_analysis_coverage_bias.md`](decision_reports/meta_analysis_coverage_bias.md).

---

## 1. What the pre-implementation audit established

Three facts measured from the committed inputs, not assumed. The probe is
read-only and its numbers are reproduced by the implementation's own accounting.

### 1.1 Ensembl→symbol resolution recovers almost nothing

| Cohort | tested | ENSG ids | ENSG with a GENCODE symbol | ENSG that are unnamed loci |
|---|---|---|---|---|
| GSE280402 | 16,941 | 2,308 | **4** | 2,248 |
| GSE114192 | 14,377 | 1,010 | **0** | 623 |
| GSE154881 | 12,267 | 428 | **0** | 404 |
| four others | — | 0 | — | — |

The decision report predicted this and it is confirmed: the Ensembl-indexed
cohorts' ENSG rows are overwhelmingly **unnamed loci**, which the five
symbol-indexed cohorts genuinely never measured. Resolving identifiers cannot
fix that, because it is not an identifier problem — it is a measurement
coverage problem. **Fracture 1 is therefore not repairable**, only reportable.

### 1.2 Symbol harmonisation does repair Fracture 2, measurably

Genes by number of cohorts measuring them, before and after harmonisation:

| cohorts measuring | raw keys | harmonised | change |
|---|---|---|---|
| 3 | 2,379 | 1,802 | **−577** |
| 4 | 1,285 | 1,170 | −115 |
| 5 | 1,355 | 1,117 | −238 |
| 6 | 1,235 | 1,297 | +62 |
| 7 | 2,941 | 3,076 | **+135** |
| 8 | 7,471 | 7,777 | **+306** |
| distinct genes | 46,963 | 46,295 | −668 |

Vintage duplicates collapse and coverage moves upward: 668 fewer apparent genes,
441 more genes at 7–8 cohorts. This is the artefact class in which six of the
manuscript's nine top-ranked genes sat.

### 1.3 A large minority of analysed symbols are not in GENCODE v44 at all

11,038 for GSE185011, 3,508 GSE153315, 2,268 GSE184050, 2,168 GSE221521. These
still match **across cohorts** by symbol string but carry **no biotype**. They
are assigned `unannotated` and are therefore invisible to Tracks A and B by
construction. That is reported, not silently dropped.

### 1.4 Standard errors are derivable exactly, not approximated

Stage 2's committed DE tables carry `gene, log2FC, stat, pvalue, padj` — no
standard-error column. Rather than re-running Stage 2 (which would modify a
committed artefact), SE is **derived from the test statistic**, which is exact
rather than approximate because each `stat` is by definition the ratio of the
estimate to its own standard error:

| Method | `stat` is | SE(log2FC) |
|---|---|---|
| DESeq2 | Wald *z* = β/SE | `log2FC / stat` |
| limma-voom, limma-trend | moderated *t* = β/SE | `log2FC / stat` |
| Welch's | *t* = β/SE | `log2FC / stat` |
| edgeR `glmQLFTest` | *F* with 1 numerator df | `abs(log2FC) / sqrt(stat)` |

This is **validated numerically**, not asserted: a test re-fits DESeq2 on one
cohort and checks the derived SE against DESeq2's own `lfcSE`, and checks the
edgeR identity against a freshly fitted `glmQLFTest`. Rows with `stat == 0`,
non-finite values, or missing `log2FC` yield no SE and are excluded from
inverse-variance synthesis **with the exclusion counted**.

---

## 2. Analysis populations

### 2.1 Cohorts

**Whole-blood primary set (7 cohorts, 456 samples):** GSE221521 (74/50),
GSE181143 (55/75), GSE114192 (52/36), GSE184050 (25/33), GSE153315 (20/10),
GSE280402 (8/8), GSE154881 (5/5).

**GSE185011 (5/5) is PBMC** and is excluded from every primary meta-analysis. It
is analysed only in a separately labelled cross-tissue sensitivity analysis
(§7). It is never pooled.

**GSE184050's tissue field reads "peripheral blood"**, which does not
distinguish whole blood from PBMC. Per the Stage 1 assessment it is retained as
whole blood **and flagged**, and because it is the cohort that survived Stage 5's
selection-aware null, a **leave-GSE184050-out sensitivity analysis** is run for
every primary result. A GEO description of peripheral blood is not treated as
establishing equivalence to whole blood.

### 2.2 Models

Both Stage 2 models are carried through: `unadj`, and `adj-PC1+PC2` where Stage 4
judged composition adjustment defensible (5 of 8 cohorts). Composition adjustment
is **not** assumed to remove confounding; §7 of the report states explicitly that
covariate controls were impossible for 3 of 7 whole-blood cohorts, including both
cohorts carrying Stage 5 held-out signal.

### 2.3 DE methods

All five are carried through — DESeq2, edgeR, limma-voom, limma-trend, Welch's —
and **every one is reported** (review 4.4). No method is selected for producing
the smallest p-values. Where a method could not run in a cohort (no raw counts),
that cohort contributes nothing to that method's meta-analysis and the absence is
counted, never imputed.

---

## 3. Canonical gene identity

### 3.1 Resolution order (deterministic)

For each analysed identifier in each cohort:

1. **ENSG** → GENCODE v44 gene-level record. If it has a real symbol →
   canonical key is that symbol (`status = ensembl_to_symbol`). If it has none →
   canonical key is the ENSG itself (`status = unnamed_locus`).
2. **Symbol** → HGNC harmonisation map (Stage 3; `prev_symbol` then
   `alias_symbol`). If resolved → current symbol (`status = symbol_harmonised`).
3. **Symbol already current** → itself (`status = current_symbol`).
4. **Ambiguous** (5 symbols, one-to-many) → **never guessed**; kept under the
   original string, `status = ambiguous_not_resolved`.
5. **Unresolved** (433) → kept under the original string,
   `status = unresolved_symbol`.
6. **Not in GENCODE v44** → kept, `status = not_in_gencode`, biotype
   `unannotated`.

### 3.2 The collision rule, carried over from Stage 5

A deprecated symbol is renamed **only when its current counterpart is absent
from that cohort's own measured set**. Where both appear, the cohort's own
quantification treated them as two features and they are not merged
(`status = vintage_collision_kept_separate`). This is the defect that forced two
Stage 5 re-runs; the rule is now applied per cohort inside the canonicaliser.

### 3.3 Guarantees

- One biological gene appears once per cohort under one canonical key.
- Two genes are never merged on name similarity — only on an HGNC
  `prev_symbol`/`alias_symbol` record or a GENCODE `gene_id`→symbol record.
- Every mapping records its source and evidence; annotation version is pinned
  (GENCODE v44, HGNC set downloaded in Stage 3).
- Resolution is a pure function of (identifier, cohort gene set, mapping tables)
  — deterministic and order-independent.

### 3.4 Auditable output

`gene_identity_map.csv`: `cohort, original_id, original_symbol, canonical_id,
canonical_symbol, biotype, coarse_class, mapping_status, mapping_evidence,
annotation_source`, plus a per-canonical-gene `cohort_coverage` table.

### 3.5 Regression tests required

- `H2AFY` + `MACROH2A1` co-present in one cohort → **not merged**, two rows kept.
- `H2AFY` alone → renamed to `MACROH2A1`.
- `TTLL11-IT1` is **never** folded into `TTLL11` (different genes; the
  `alias_symbol` route that produced this must not fire).
- `USP12-AS2` → `USP12-AS1` and `BRWD1-IT2` → `BRWD1-AS1` likewise blocked.
- An ambiguous symbol is never silently resolved.

---

## 4. Three analytical tracks

Driven by Stage 5's finding that a common gene space retains 40.7% of
protein-coding genes but **1.8% of lncRNAs** (94 of 5,110) and **0%** of
unannotated loci. A single pooled replication analysis would therefore be, in
effect, a protein-coding analysis wearing a transcriptome-wide label.

- **Track A — protein-coding.** Context and a comparison baseline for Track B.
  Explicitly **not** evidence about lncRNA biology.
- **Track B — lncRNA. The primary analysis for the manuscript's question.**
  Eligible lncRNA count, per-gene cohort measurability, cohorts contributing a
  valid estimate, directional consistency, effect sizes with uncertainty, and
  adjusted p-values are all reported. The 94-gene common-space figure is stated
  wherever a common-space restriction applies, and **94 genes are never
  described as the lncRNA transcriptome**.
- **Track C — combined.** Secondary context only; never substituted for Track B.

Each track is analysed on its own gene universe with its own BH family.

---

## 5. Replication framework

### 5.1 Coverage stratification

Results are reported within strata of the number of cohorts contributing a valid
estimate: **3, 4, 5, 6, 7** (and 8 only in the PBMC-inclusive sensitivity
analysis). Every candidate row carries its actual coverage. A 3-cohort gene is
never ranked against a 7-cohort gene without the stratum being shown.
`min_cohorts = 3` is retained from the original method so the comparison in §8 is
like-for-like.

### 5.2 Directional concordance and the correct null

Per gene: contributing cohorts *k*, positives, negatives, concordance fraction,
and an **exact binomial probability**. Two nulls are distinguished and both
reported:

- **Direction chosen after seeing the data** (what the manuscript's criterion
  does): P(all *k* agree) = 2 × 0.5^*k*. At *k* = 3 this is **0.25**.
- **Prespecified direction**: P = 0.5^*k*. At *k* = 3, 0.125.

Three-of-three agreement is therefore treated as **limited evidence** and is
never given maximum replication credit. The published criterion's linear
discount `2 × concordance − 1` awards 3/3 a multiplier of 1.0 — its maximum —
which is the backwards incentive the decision report identified.

### 5.3 Effect-size synthesis and heterogeneity

Per gene: per-cohort log2FC and derived SE; fixed-effect inverse-variance pooled
estimate with 95% CI; random-effects (DerSimonian–Laird) estimate with τ²;
Cochran's *Q*, its p-value, and *I*².

**Random effects are flagged unstable where k < 5** — τ² is poorly estimated from
few studies — and the fixed-effect estimate is the one reported alongside, with
the instability stated rather than hidden. Statistical significance and
effect-size consistency are reported as separate columns and never conflated.

### 5.4 Methods compared, none selected for its p-value

1. Fixed-effect inverse-variance — assumes one common true effect; sensitive to
   SE derivation; the most interpretable effect estimate here.
2. Random-effects DL — allows between-cohort variation; unstable at k < 5.
3. Stouffer weighted-Z (√n weights) — reproduces the original manuscript's
   method for comparison. **Sample-size weighting is not evidence of independent
   replication**, and is labelled as such wherever reported.
4. Directional concordance (§5.2) — replication evidence proper, reported
   separately rather than folded into a composite score.

Transparent effect-size synthesis plus separately reported directional
replication is preferred over any composite score. **No concordance weighting is
promoted to the primary analysis in Stage 6**: the binomial-weighted variant is
computed and reported as one of four criterion variants, and its benchmarking is
Stage 7's job (review item 13). Until benchmarked it is a sensitivity analysis.

### 5.5 Criterion variants, all emitted

Per the decision report's interim instruction, all four are computed and none is
designated "the" primary result in manuscript text pending author confirmation:

- **V1** published criterion on raw identifiers (reconstruction baseline)
- **V2** published criterion on harmonised identifiers
- **V3** V2 reported within coverage strata
- **V4** binomial-weighted replication credit

### 5.6 Multiple testing

BH within prespecified families: **track × DE method × model × coverage
stratum**. Family sizes, raw p, adjusted p and the correction method are all
reported. A global BH across each track is reported **in addition**, never
substituted. Families are fixed here, before results exist, and are not
re-chosen afterwards.

---

## 6. Review Phase 4 items

- **4.1 overlap** — pairwise Jaccard of each cohort's significant-gene set, plus
  a hypergeometric test against the shared tested universe; computed for
  single-method baselines and for Stage 5 quality-selected signatures, so the
  question "does selection improve reproducibility?" gets a number.
- **4.2 directional concordance** — §5.2, reported overall and per track.
- **4.3 Stouffer on quality-selected signatures** — the meta-analysis restricted
  to the union of Stage 5's selected signature genes, asking directly whether
  method selection rescues missed signal.
- **4.4 every method reported** — per-method table of reproducible genes and best
  padj. If no method yields reproducibility, that is the stronger conclusion.

---

## 7. PBMC sensitivity analysis

GSE185011 analysed alone and compared with whole-blood results for directional
consistency only. Labelled **cross-tissue exploratory evidence** everywhere.
PBMC agreement is explicitly **not** independent whole-blood replication.

---

## 8. Original-versus-revised comparison

The original pipeline (`02_meta_analysis_deg.py`: Welch's, Stouffer √n,
`effect_score = weighted_log2FC × (2·concordance − 1)`, `min_studies = 3`) is
**reconstructed from validated inputs** and compared to the revised framework.
Reported per gene: original rank and the disposition — retained, merged into
another canonical gene, excluded by coverage, reclassified by biotype, or
unchanged — with changes in log2FC, p, padj and concordance.

Every original headline candidate is audited individually, including the
identifier artefacts named in the Stage 3 report. **No candidate is silently
dropped**; each disposition carries a stated reason.

Historical outputs under `data/tables/` are read, never modified.

---

## 9. Pooled ComBat-seq comparison (review item 5)

Review item 5 asks for a ComBat-seq-style pooled comparison so readers can see
how much of a pooled analysis is pooling-driven. `sva` is **not installed** in
this environment. Adding it is a tooling install, not a method substitution, and
it is recorded as a deviation. If installation fails, the comparison is reported
as **not performed**, with the reason — it is never approximated by a different
batch-correction method presented as ComBat-seq.

Note this comparison is scoped to raw-count cohorts only: ComBat-seq requires
integer counts, so the two pre-normalised cohorts cannot enter it, and that
restriction is stated with the result.

---

## 10. Outputs

`results/revised/meta_analysis/` — gene identity map, cohort coverage,
per-track results (A/B/C), directional concordance, effect-size and
heterogeneity, criterion variants V1–V4, original-vs-revised comparison,
candidate disposition, PBMC sensitivity, overlap/Jaccard, per-method summary;
figures with a documented data source each;
`docs/stage6_meta_analysis_report.md`.

Every reported number is generated from a committed CSV by a script, not
hand-typed, as in Stage 5.

---

## 11. Interpretive discipline

Four conclusions are distinguished and not used interchangeably:

1. **No statistically significant evidence** — the test did not reject.
2. **No reproducible evidence** — effects did not replicate across cohorts.
3. **Evidence of negligible effects** — the CI excludes effects of interest.
4. **Evidence of biological absence** — *not available from these data.*

The Stage 7a power result stands: the meta-analysis had power **0.048** at
d = 0.3 and **0.678** at d = 0.5 against a genome-wide threshold. The null is
therefore uninformative below roughly 1.3-fold. A non-significant result here is
**never** described as proof that no biological effect exists, and no
exploratory candidate is described as a validated biomarker.
