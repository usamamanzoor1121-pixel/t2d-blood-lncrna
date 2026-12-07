# Stage 10 design — manuscript integration, reviewer response, editorial QC

Branch `scientific-revision-medvedeva`. Written **before** substantive manuscript
editing, per [`docs/revision_protocol.md`](revision_protocol.md) §A3. Departures
are recorded as deviations in Part B (next free id: **B35**).

Stage 10 is synthesis and editorial quality control. **It opens no new
exploratory analysis.** Where a number is needed it is read from a committed
Stage 0–9 output; where a claim cannot be traced to one, that is itself the
finding.

---

## 0. Pre-edit audit — completed before this document

| Check | Result |
|---|---|
| Branch | `scientific-revision-medvedeva` |
| HEAD at audit | `93057b4` |
| Working tree | clean apart from the pre-existing untracked `PROJECT_CLEANUP/` |
| Remote / push | **no remote configured; nothing has been pushed** |
| Stage 0–9 commits | all present (38 commits); B29 resolved at `93057b4` (deviation B34) |
| Baseline manuscript | **`Manuscript-FINAL (2).docx`** — tracked in git, and identified by Stage 0 (`docs/technical_audit.md` line 15) as the copy the author placed in the project |
| Superseded draft | `Manuscript.docx` — gitignored, older, retained only for diffing. **Not** the baseline, and not combined with it |
| Reviewer source | `docs/review/medvedeva_review_2026-11.md`, 316 lines, 15 numbered critiques in Part 1 |
| Extracted baseline | 235 paragraphs, 23 sections, 27 carrying EndNote citation fields |

**Neither DOCX is modified by Stage 10.** The revised manuscript is a new file.

### 0.1 Stage numbering

The task brief numbers stages slightly differently from this repository. The
repository's own numbering governs, and the mapping is recorded once here:

| Brief | Repository |
|---|---|
| "Stage 1 power" | Stage 7a, `results/revised/power/` |
| "Stage 3 cell composition" | Stage 4, `docs/stage4_deconvolution_report.md` |
| "Stage 4 clinical covariates" | Stage 1, `results/revised/metadata/` |

---

## 1. Numbers verified against committed outputs before any editing

Each was recomputed from the committed data, not taken from a summary.

| Quantity | Value | Source |
|---|---|---|
| Original scope | 8 cohorts, **466** samples | manuscript; reconciles as 450 covariate-mapped + 16 GSE280402 |
| **Whole-blood primary** | **7 cohorts, 456 samples, 239 T2D / 217 Control** | `docs/stage6_meta_analysis_report.md` line 115; independently reconstructed as 440 + 16 |
| PBMC sensitivity | GSE185011, 10 samples (5/5) | `results/revised/metadata/per_sample_covariates.csv` |
| Genes evaluable, k≥3 whole blood | **15,096** — 13,220 protein-coding, 984 lncRNA, 892 other | `gene_cohort_coverage.csv.gz` |
| **Published criterion, all 4 variants** | **0 genes at padj<0.05** | `criterion_variant_summary.csv` |
| Uncorrected-p candidate pool | 68 (V1) → **47** (V3), −31% | same |
| **Revised FE synthesis, BH within stratum** | **99 protein-coding + 7 lncRNA significant** | `meta_A_*.csv.gz`, `meta_B_*.csv.gz` |
| Stage 7 stability | **0 highly stable in any track**; 82 rows = **60 distinct** protein-coding moderately stable | `stability_classification.csv.gz` |
| Power (genome-wide α) | d=0.3 → **0.048** (1.20×); d=0.5 → **0.678** (1.36×); d=0.8 → 1.000 (1.63×) | `results/revised/power/power_report.txt` |
| Composition adjustment | removes **75–98%** of within-cohort signal; adjusted model leaves **8** stable genes | `docs/stage4_deconvolution_report.md` |
| Stage 8 granule cluster | 9 of 60 genes; removing CAMP+MMP8 leaves **1 of 18** terms significant | `docs/stage8_enrichment_report.md` §7.4 |
| Stage 9 motifs | 90/90 rows reproduced; **44** significant vs shuffled DNA, **0** vs real promoters | `trackA_reproduction.tsv`, `motif_enrichment_results.tsv` |

### 1.1 The distinction the revised paper turns on

The original reported **no significant gene**. That is **confirmed** under the
published criterion, and remains true after identifier harmonisation and
whole-blood restriction (V3: 0 of 15,096).

The revised analysis adds a **different** synthesis — fixed-effect
inverse-variance with BH applied within coverage stratum — and under *that*
criterion 99 protein-coding and 7 lncRNA genes are significant. This is not a
contradiction of the original; it is a different and more sensitive estimator.
**Stage 7 then shows that none of those genes is stable**: zero reach "highly
stable", and removing the largest cohort replaces roughly 90% of the list.

The manuscript must present all three facts together. Reporting only the first
would understate what the revised method finds; reporting only the second would
overstate it.

---

## 2. Errors already found in the baseline, to be fixed

These were found while reading the baseline and are recorded now so the fixes
are traceable rather than silent:

| # | Location | Problem |
|---|---|---|
| E1 | Abstract ¶7 | "a biologically logical, hypothesis-generating pattern**All three** Wang et al. panel transcripts" — a missing sentence break, **and** "All three ... matched to known genes (CHCHD2, GRINA)" names two genes while the next sentence says the third could not be matched. The superseded draft correctly read "Two of the three". FINAL (2) introduced the error |
| E2 | Results ¶84 | "the top four genes identified as significantly associated with **survival**" — there is no survival analysis anywhere in this project |
| E3 | Abstract ¶7 vs Results ¶84 | Abstract names EPHA2, TPCN1, ZBED3 + 3 lncRNAs; Results names EPHA2, LAS1L, TM9SF4, ZBED3. The two candidate lists do not agree |
| E4 | Abstract ¶6 | "eight ... cohorts, 466 samples" is correct for the original scope but must not be carried into statements about the revised whole-blood primary analysis (7 / 456) |

E1–E3 are factual errors in the baseline, not interpretive disagreements.

---

## 3. Binding scientific decisions carried into the manuscript

Fixed by Stages 0–9 and **not** to be weakened. The manuscript may not:

- call exploratory candidates validated biomarkers, or call anything
  "replicated" that is not;
- present the Stage 8 granule enrichment as **independent replication** — it is
  not, and it shares CAMP and MMP8 with the PC-B control;
- describe unadjusted whole-blood differential expression as evidence of
  **cell-intrinsic** regulation;
- treat motif occurrence as transcription-factor binding or activity;
- present the Stage 6 discovery list as a stable signature;
- report "82" as a gene count;
- conceal the **failed TXNIP positive control**, the **negative motif result**,
  or the unresolved **cell-composition confounding**;
- claim preregistration, or claim byte-for-byte archival of all nine original
  promoter sequences (six were re-fetched; the Ensembl release is unrecoverable);
- state that a positive control validating technical machinery (PC-T) validates
  T2D biology.

Terminology is held to one meaning throughout: whole blood ≠ PBMC; differential
expression ≠ biomarker validation; association ≠ causation; motif occurrence ≠
binding; enrichment ≠ mechanism; exploratory ≠ replicated; technical ≠
biological positive control; **distinct genes ≠ gene–method–model rows**.

---

## 4. Deliverables

Under `results/revised/stage10/` unless noted.

| # | File | Content |
|---|---|---|
| 1 | `manuscript_revised.docx` | the revised manuscript (new file; baseline untouched) |
| 2 | `response_to_reviewer.docx` | point-by-point reply to all 15 critiques |
| 3 | `supplementary_tables.xlsx` | publication-ready supplementary tables |
| 4 | `stage10_claim_audit.tsv` | every audited claim, with evidence status and action |
| 5 | `stage10_figure_table_audit.tsv` | every figure and table, with placement and provenance |
| 6 | `stage10_reference_audit.tsv` | every citation, verified |
| 7 | `stage10_reviewer_comment_mapping.tsv` | critique → stage → output → manuscript section |
| 8 | `stage10_change_log.md` | what changed and why |
| 9 | `stage10_final_quality_report.md` | validation results and readiness assessment |

Markdown working copies of the manuscript and response live under `docs/`.

## 5. Validation, fixed in advance

- `scripts/manuscript/validate_manuscript_numbers.py` re-reads the committed
  outputs and checks every machine-checkable numerical claim in the revised
  manuscript. A claim that cannot be traced is reported, not quietly passed.
- `tests/test_stage10.py` asserts the binding decisions directly: the 82-vs-60
  distinction, the 7/456/239/217 cohort figures, 0 highly stable, 0 motifs
  against real promoters, the prohibited-phrase list, and that the baseline
  DOCX is byte-identical to its committed version.
- The full Stage 6/7/8/9 and R suites must pass with **zero skipped**
  assertions, and the Stage 6 `.csv.gz` correction must remain active.
- Generated DOCX files are opened and inspected after generation.

## 6. What Stage 10 will not do

No new exploratory analysis; no re-running of Stage 0–9 analyses except to read
their outputs; no edit to any Stage 0–9 result file; no change to authorship,
affiliations or author order; no push.

**If the evidence does not support a positive narrative, the manuscript says
so.** The contribution being claimed is the systematic reproducibility
assessment, not a biomarker discovery.
