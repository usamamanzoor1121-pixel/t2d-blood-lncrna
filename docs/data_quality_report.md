# Data Quality Report

Date: 2026-11-11. Stage 1 deliverable (Part 6 of the master instruction). All checks
below were run directly against files in `data/raw/` and `data/processed/` in this
repository — nothing here is taken from the manuscript's own prose without
independent verification. This version supersedes an earlier draft written before
the three missing series matrices (see §2) were successfully fetched.

## 1. Sample-count reconciliation

Already performed and passed in `docs/technical_audit.md` §2.4: all 8 cohorts'
T2D/Control counts, and the headline 244/222/466 total, independently reconcile
exactly across the manuscript, `RESULTS_SUMMARY.md`, and the historical run logs.
No discrepancy found. Not repeated here.

## 2. Clinical covariate availability (draft S1)

Three cohorts (GSE280402, GSE154881, GSE185011) had no `series_matrix.txt.gz` on
disk at the start of this stage — only their primary supplementary expression file
had been downloaded originally. A direct fetch from
`https://ftp.ncbi.nlm.nih.gov/geo/series/<ACC-prefix>nnn/<ACC>/matrix/<ACC>_series_matrix.txt.gz`
succeeded for all three (HTTP 200, now saved into their respective
`data/raw/<ACC>/` folders) — the earlier working assumption that this host was
unreachable was based on a different, unrelated host (`ftp.ebi.ac.uk`) and should
not have been generalised; corrected here before, not after, the conclusion was
written into any downstream document.

> **This section was revised on 2026-11-11 (same day) after the naive parse it
> originally relied on was found to be wrong in two cohorts.** The authoritative
> version of this table is now generated programmatically by
> `scripts/metadata/extract_cohort_covariates.py` into
> `results/revised/metadata/covariate_availability.csv` (draft supplementary
> table S1). Two corrections were necessary, both of which would have silently
> corrupted covariate-adjusted models downstream:
>
> 1. **GEO characteristics rows are not field-aligned across samples.** Parsing a
>    series matrix by "whichever field the *first* sample put in that row" — the
>    obvious implementation, and the one used in this report's first draft — is
>    unsafe. GSE181143 proves it: for **60 of its 130** analysed samples, the row
>    that holds `Sex: Male` for other samples instead holds `tissue: whole blood`.
>    The first draft therefore recorded sex as fully available for GSE181143 when
>    it is in fact available for only **70/130 (54%)**.
> 2. **Published metadata is not the same as *usable* metadata.** GSE280402 does
>    publish `Sex` per GSM, but its GEO sample titles are subject-indexed
>    ("…T2D, subj5") while its count-matrix columns are subject codes ("K_O",
>    "T2D102"), and the two orderings differ (series: 7 T2D, 8 Control, 1 T2D;
>    matrix: 8 Control then 8 T2D). There is **no reliable mapping**, so its sex
>    data cannot be attached to an expression column at all without information
>    from the original authors. Joining by row order would have produced a
>    plausible-looking but wrong covariate column.

| Accession | Characteristic fields published | Age usable | Sex usable | BMI | HbA1c | Duration/Treatment | Other usable fields |
|---|---|---|---|---|---|---|---|
| GSE221521 | `cell type`, `tissue` (series matrix); supplementary xls has only `gene_id/gene_name/description/gene_type/locus` + per-sample FPKM | No | No | No | No | No | — |
| GSE280402 | `tissue`, `subject status`, `Sex` | No | **No — published but UNMAPPABLE** (see note 2 above) | No | No | No | — |
| GSE154881 | `disease state`, `tissue`, `age` | **Yes (10/10)** | No | No | No | No | — |
| GSE153315 | `age`, `disease`, `gender`, `group`, `tissue` | **Yes (30/30)** | **Yes (30/30)** | No | No | No | `group` = responder/non-responder_T2D |
| GSE185011 | `tissue`, `age` | **Yes (10/10)** | No | No | No | No | — |
| GSE184050 | `age`, `disease state`, `individual`, `sample type`, `Sex`, `timepoint` | **Yes (58/58)** | **Yes (58/58)** | No | No | No | `timepoint` (baseline/follow-up), `individual` (subject id) |
| GSE181143 | `disease state`, `donor id`, `Sex`, `site`, `tb status`, `timepoint`, `tissue` | No | **Partial — 70/130 only** (see note 1 above) | No | No | No | `site`, `donor id`, `timepoint` |
| GSE114192 | `patient id`, `disease state (disease_category)`, `field_site`, `tissue` | No | No | No | No | No | `field_site` (country), `patient id` |

**Corrected headline finding: age is usable for 4/8 cohorts (GSE154881,
GSE153315, GSE185011, GSE184050, all with complete coverage); sex is usable for
2/8 with complete coverage (GSE153315, GSE184050) plus 1 partial (GSE181143,
70/130). BMI, HbA1c, diabetes duration and treatment are published by 0/8
cohorts.** Only **two** cohorts (GSE153315, GSE184050) support a
`~condition + age + sex` model on complete data.

**Implication for Issue 4 / Phase 1.3**: a covariate-adjusted sensitivity analysis
is genuinely possible, but only for a minority of the dataset — and notably *not*
for the two largest cohorts (GSE221521 n=124, GSE114192 n=88), neither of which
published age or sex at all. No imputation will be attempted (explicitly forbidden
by the review). The per-cohort model actually used is recorded in the
`adjustable_model` column of the generated S1 table.

**Sample-label validation (new, and a genuine positive result)**: the same script
cross-checks, for every mappable sample, that the diagnosis implied by the GEO
series matrix matches the diagnosis recorded in `data/processed/<ACC>_meta.csv`.
**All 450 mapped samples across 7 cohorts agree; zero mismatches.** This is an
independent confirmation that the original pipeline's per-cohort case/control
assignment — including its more intricate exclusion logic for GSE181143 (non-TB,
timepoint 0) and GSE114192 (DM_only vs Healthy_Control) — is correct. GSE280402
(16 samples) could not be checked this way for the mapping reason above.

### 2.1 Age and sex balance between groups, where measurable

| Cohort | Age: T2D vs Control | Sex (F/M, T2D vs Control) | Comment |
|---|---|---|---|
| GSE154881 | 56.4 vs 46.2 — **+10.2 y** | n/a | Largest imbalance in the dataset, in a 5-vs-5 cohort that cannot support age adjustment (df too low) |
| GSE153315 | 51.8 vs 43.8 — **+8.0 y** (Welch p = 0.059) | 13F/7M vs 4F/6M (Fisher p = 0.26) | Substantial age imbalance, but age *is* adjustable here (n = 30) |
| GSE185011 | 58.8 vs 56.2 — +2.6 y | n/a | Well balanced |
| GSE184050 | 52.4 vs 53.7 — **−1.3 y** | 20F/5M vs 28F/5M | Best-balanced cohort in the dataset |
| GSE181143 | not published | 14F/11M vs 28F/17M (of the 70 with usable sex) | — |
| GSE221521, GSE280402, GSE114192 | not usable | not usable | — |

This matters because of a pattern visible once the four-method DE results exist
(see `docs/stage2_de_methods_report.md`): the two cohorts with the largest
case/control age gaps (GSE154881 +10.2 y, GSE153315 +8.0 y) are also among those
yielding the most apparently-significant genes, while the best-balanced cohort
(GSE184050, −1.3 y) yields none under any method. That is **suggestive, not
demonstrative** — and it is directly testable for GSE153315, where age and sex are
both adjustable; that test is a Stage 4 deliverable.

## 3. Tissue-type discrepancy — a materially important finding

Every cohort's `tissue` characteristic was pulled directly (not assumed from the
manuscript's own "whole blood" framing):

| Accession | GEO `tissue` field, verbatim |
|---|---|
| GSE221521 | `Blood` |
| GSE280402 | `Whole blood` |
| GSE154881 | `Blood` |
| GSE153315 | `Whole Blood` |
| GSE185011 | **`Peripheral blood mononuclear cells`** |
| GSE184050 | `peripheral blood` |
| GSE181143 | `whole blood` |
| GSE114192 | `whole blood` |

**GSE185011 is explicitly PBMC-derived, not whole blood.** PBMCs are the
mononuclear fraction obtained after density-gradient separation and by definition
exclude neutrophils and other granulocytes entirely — the exact tissue-type
distinction Issue 3 itself warns about ("avoid using PBMC-only references as if
they represented complete whole blood"), except here it is one of the eight *input
cohorts themselves*, not merely a deconvolution reference, that is PBMC-derived.
This was not previously disclosed anywhere in the manuscript, README, or
RESULTS_SUMMARY.md, all of which describe the dataset uniformly as "8 whole-blood
cohorts." The 02_ pipeline currently treats GSE185011 identically to the other 7
cohorts for DE and meta-analysis purposes.

This is a genuine, previously-undisclosed data-quality issue that is squarely
Issue 3/Issue 4 territory and materially affects the paper's own framing
("Genome-Wide ... Meta-Analysis of Type 2 Diabetes Whole Blood Transcriptomes").
**A decision report has been opened**:
`docs/decision_reports/gse185011_pbmc_tissue_mismatch.md` — this is not resolved
unilaterally here; three defensible options (exclude GSE185011 from the primary
analysis; keep it but reframe the paper as "whole blood and PBMC" or run it as a
labelled sensitivity exclusion; keep it with a strengthened limitation) are laid
out there for the author/user to choose among, since discarding a cohort outright
is exactly the kind of cohort-inclusion decision Part 8 reserves for human judgment.

GSE184050's `peripheral blood` and GSE221521/GSE154881's bare `Blood` labels are
*not* flagged as equivalent problems — "peripheral blood" and "blood" are common
GEO shorthand for whole blood draws (as opposed to the explicit, unambiguous
"mononuclear cells" qualifier GSE185011 carries) — but their source publications
([6] for GSE184050; GSE154881 has no linked publication) should still be spot-
checked before the revised manuscript repeats "whole blood" for all 8 cohorts
without qualification. Tracked as a lower-priority follow-up, not a second decision
report.

### 3.1 GSE114192: the "4 countries" claim is wrong for the analysed subset

Verified directly against GSE114192's own series matrix by cross-tabulating
`field_site` against `disease state (disease_category)` for all 249 samples, then
restricting to the 88 samples the pipeline actually analysed:

| field_site | DM_only | Healthy_Control | IH | TB_DM | TB_IH | TB_only | total |
|---|---|---|---|---|---|---|---|
| Indonesia | **0** | **0** | 0 | 19 | 5 | 14 | 38 |
| Peru | **0** | **0** | 0 | 12 | 9 | 11 | 32 |
| Romania | 19 | 12 | 4 | 15 | 10 | 10 | 70 |
| South_Africa | 33 | 24 | 6 | 15 | 20 | 11 | 109 |
| **total** | **52** | **36** | 10 | 61 | 44 | 46 | **249** |

GSE114192 *as a series* does span four countries — but **Indonesia and Peru
contributed zero DM_only and zero Healthy_Control samples**. Every one of the 88
samples in the analysed T2D-vs-Control contrast comes from **Romania (31) or
South Africa (57)**. Three separate project documents state otherwise:

- Manuscript Table 1, Notes column: "Non-TB DM_only vs Healthy_Control; **4 countries**" — incorrect for the analysed subset.
- `README.md` cohort table: "Non-TB DM_only vs Healthy_Control (**4 countries**)" — incorrect.
- `RESULTS_SUMMARY.md`: "GSE114192 **incidentally adds real population/ancestry diversity (4 countries across 3 continents)** to the meta-cohort" — incorrect.

The manuscript's broader abstract claim of "eight independent GEO series from
**four or more countries**" happens to survive, but by a different route than
stated: the four countries actually represented across the whole analysed
meta-cohort are **Romania and South Africa** (from GSE114192) plus **India and
Brazil** (from GSE181143's three sites). That derivation needs to replace the
current one.

**Second, independent error in the same paragraph.** Manuscript §2.2 states that
excluding TB-positive and TB-inconclusive samples from GSE114192 "resulted in the
exclusion of **88 out of 289** total samples." Both numbers are wrong: the series
contains **249** samples (not 289), and **88 is the number retained, not
excluded** — 161 samples were excluded. The sentence inverts its own meaning.

Neither error affects any computed result (the analysis itself used the correct 88
samples, as independently confirmed by the sample-label validation in §2), but all
four statements must be corrected in the revised manuscript, README and results
summary. Logged here rather than in `docs/editorial_issues.md` because these are
data-accuracy errors, not typography.

## 4. Expression matrix integrity (`data/processed/*_expr.csv`)

| Accession | Shape (genes × samples) | NaNs | Negative values | Duplicate gene-symbol rows | Values look like... |
|---|---|---|---|---|---|
| GSE221521 | 59,471 × 124 | 0 | 0 | 0 | Integer raw counts |
| GSE280402 | 61,471 × 16 | 0 | 0 | 0 | **Fractional "expected/estimated" counts** (see §5 below — not true raw integer aligned-read counts) |
| GSE154881 | 59,431 × 10 | 0 | 0 | 0 | Integer raw counts |
| GSE153315 | 55,765 × 30 | 0 | 0 | 2 | Integer raw counts |
| GSE185011 | 39,898 × 10 | 0 | 0 | 2 | FPKM (continuous, already normalised); **PBMC, not whole blood — see §3** |
| GSE184050 | 24,737 × 58 | 0 | 0 | 0 | "Normalized counts" (continuous, already normalised — matches its GEO-supplied filename) |
| GSE181143 | 38,633 × 130 | 0 | 0 | 0 | Integer raw counts |
| GSE114192 | 62,786 × 88 | 0 | 0 | 0 | Integer raw counts |

No missing values (`NaN`) and no negative expression values anywhere — both good
signs for data integrity. The duplicate gene-symbol rows in GSE153315/GSE185011 are
already handled correctly downstream (`02_meta_analysis_deg.py::load_cohort`
collapses them via `groupby(index).sum()` before any statistics are computed), so
this is a documented, already-mitigated data characteristic, not an open bug.

## 5. GSE280402 is not true raw-count data

`01_parse_cohorts.py`'s own docstring and the manuscript both describe GSE280402 as
"RNA-seq" without further qualification, and `02_meta_analysis_deg.py` does **not**
list it in `ALREADY_NORMALISED` — meaning it currently receives the same
median-of-ratios size-factor normalisation as the other "raw count" cohorts. Direct
inspection of `data/raw/GSE280402/counts.tsv.gz` (sample values: `17.7118`,
`19.6661`, `11.7891`, `71.68`, `15.7529`, `1.17433`, ...) shows this file actually
contains **fractional transcript-level expected/estimated counts** (consistent with
output from a probabilistic quantifier such as RSEM or Salmon/Kallisto in
counts-mode, not integer reads-per-transcript from direct alignment counting). This
was never previously documented anywhere in the repository.

**This does not invalidate the existing Welch's t-test result** — log2-transforming
and testing continuous expected counts is standard practice and the existing
median-of-ratios step is a reasonable, defensible normalisation for this kind of
data too. **It does matter for Stage 2 (Issue 2)**: DESeq2 and edgeR are built
around a negative-binomial model that technically expects integer counts; the
standard, disclosed way to use RSEM/Salmon-style expected counts with them is to
round to the nearest integer first (a well-established practice in exactly this
situation — e.g. `tximport`'s own documented countsFromAbundance workflow), which
this revision will do explicitly and will document in the per-cohort method
provenance, rather than either silently passing fractional values into DESeq2/edgeR
(which can produce confusing internal warnings) or silently excluding the cohort.

## 6. Per-cohort differential-expression method eligibility (feeds Stage 2)

| Accession | Welch's t-test (existing) | DESeq2 / edgeR (need integer counts) | limma-voom (needs counts for `voom()`) | limma on log-values (always valid) |
|---|---|---|---|---|
| GSE221521 | ✅ | ✅ raw integer counts | ✅ | ✅ |
| GSE280402 | ✅ | ✅ **after rounding** expected counts to nearest integer (disclosed) | ✅ after rounding | ✅ |
| GSE154881 | ✅ | ✅ raw integer counts | ✅ | ✅ |
| GSE153315 | ✅ | ✅ raw integer counts (after collapsing 2 duplicate rows) | ✅ | ✅ |
| GSE185011 | ✅ (pending decision report §3) | ❌ **not valid** — FPKM only, no raw counts retained anywhere in `data/raw/` | ❌ not valid — `voom()` needs counts | ✅ on log2(FPKM+1) |
| GSE184050 | ✅ | ❌ **not valid** — only "normalized counts" retained, not raw counts | ❌ not valid | ✅ on log2(normcount+1) |
| GSE181143 | ✅ | ✅ raw integer counts | ✅ | ✅ |
| GSE114192 | ✅ | ✅ raw integer counts | ✅ | ✅ |

This table is the concrete answer to Issue 2's instruction to "document the reason"
wherever a method cannot validly be applied: **GSE185011 and GSE184050 can only
ever be analysed with Welch's t-test or limma-on-log-values** in this revision,
because no raw count file for either was ever deposited/retained — this is a
property of the public data, not an engineering shortcut, and re-obtaining raw
counts for these two (if even possible — some GEO series only ever provide FPKM)
would require contacting the original authors, which is out of scope here.

## 7. Housekeeping note (carried over from the technical audit)

`data/tables/meta_analysis_deg_lncRNA_partial.csv` is a superseded interim-run
artifact (7-cohort partial result, timestamped ~4h before the final 8-cohort file)
that is not referenced by any script, document, or figure. Recommended action:
move it into a new `analysis/original/` provenance folder with a short README
noting its provenance, rather than deleting it (nothing here is deleted per Part
5.2) — scheduled for the repository-restructure step rather than done ad hoc now.

## 8. Summary of Stage 1 status

- Sample counts: reconciled, no discrepancy (done in Stage 0).
- Clinical metadata: fully inventoried across all 8 cohorts, including the 3 whose
  series matrices had to be freshly fetched this stage; materially better coverage
  than the first draft of this report found, but BMI/HbA1c/duration/treatment
  remain unavailable for all 8 cohorts from public GEO data.
- **New, previously undisclosed finding**: GSE185011 is PBMC-derived, not whole
  blood — flagged with a dedicated decision report rather than resolved
  unilaterally.
- Expression matrices: no missingness/negative-value integrity problems found; one
  previously undocumented data-characteristic (GSE280402's fractional counts) found
  and disclosed, with a defensible, disclosed handling plan for Stage 2.
- Per-cohort DE-method eligibility table: produced, ready to drive Stage 2's actual
  implementation.
- No further follow-up metadata fetches outstanding — all 8 series matrices are now
  present and have been inspected directly.
