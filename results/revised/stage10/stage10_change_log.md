# Stage 10 change log

What changed in the manuscript, and why. Every entry names the evidence that
forced the change, so a reader can check the change rather than take it on
trust.

- **Baseline:** `Manuscript-FINAL (2).docx`, unmodified (byte-identical to its
  committed version; asserted by `tests/test_stage10.py` §1).
- **Revised manuscript:** `results/revised/stage10/manuscript_revised.docx`,
  working copy `docs/manuscript_revised.md`.
- **Claim-level record:** `stage10_claim_audit.tsv` — 42 claims audited:
  15 supported, 15 contradicted, 9 partially supported, 3 unresolved;
  23 revise, 10 qualify, 6 retain, 3 remove.

---

## 1. Changes that alter the paper's conclusion

### 1.1 The central claim

The baseline presented a null result alongside a six-candidate list described as
putative biomarkers, with a regulatory interpretation built on promoter motifs.
The revised manuscript presents a reproducibility assessment: the published
criterion's null is confirmed, a more sensitive synthesis does return significant
genes, and none of those genes survives removing a single cohort.

Changed because Stage 7 finds **0 highly stable genes in any track** and finds
that removing GSE221521 multiplies the discovery count tenfold while replacing
roughly 90% of the list (Jaccard 0.068). A list that behaves that way is not a
candidate list.
*Claims C27, C28, C32. Source: `stage7/stability_classification.csv.gz`,
`docs/stage7_validation_report.md` §4.2.*

### 1.2 The title

Now states the finding and the correct scope: seven public whole-blood cohorts,
not eight. The baseline's eight-cohort framing is retained only for the
assembled dataset.
*Claim C01 (supported for the assembled scope), E4 in `stage10_design.md`.*

### 1.3 The motif interpretation is withdrawn

The baseline attributed regulatory meaning to HOCOMOCO v11 matches in candidate
promoters. Removed.

Changed because Stage 9 reproduced the original scan exactly (90 of 90 rows,
identical scores and positions) and in doing so established that it applied no
background, no null model, no p-value and no correction. Re-analysed properly,
44 motifs are significant against dinucleotide-shuffled DNA and **none against
200 real promoters**; NR1H4 and PPARA, two of the four implicated factors, are
at 0.00 and 0.71 TPM in GTEx whole blood, last of 54 tissues; and all four
factors fall in a single PWM-similarity cluster.
*Claims C18, C29. Source: `stage9/trackA_reproduction.tsv`,
`stage9/motif_enrichment_results.tsv`, `stage9/tf_gtex_expression.csv`.*

### 1.4 Cell composition moves from a Limitations aside to a Results section

Changed because adjustment removes **75–98%** of within-cohort signal and leaves
eight stable protein-coding genes. A confounder of that size is a result.
*Claims C12, C13, C21. Source: `docs/stage4_deconvolution_report.md`.*

---

## 2. Factual errors in the baseline, corrected

| # | Baseline text | Correction | Evidence |
|---|---|---|---|
| E1 | "**All three** Wang et al. panel transcripts could be matched to known genes (CHCHD2, GRINA)" — names two genes, and the next sentence says the third could not be matched | "**Two of the three**" — the wording an earlier draft had and the submitted version lost | `stage8/table_10_candidate_disposition.csv`; claim C04 |
| E2 | "the top four genes identified as significantly associated with **survival**" | Removed. **There is no survival analysis anywhere in this project** | no survival output exists in `results/`; claim C16 |
| E3 | Abstract names EPHA2, TPCN1, ZBED3 + 3 lncRNAs; Results names EPHA2, LAS1L, TM9SF4, ZBED3 — two mutually inconsistent candidate lists | Both removed; the candidate framing is withdrawn under reviewer critique 6 | claim C17 |
| E4 | "eight … cohorts, 466 samples" used for revised results | Retained for the assembled dataset; revised results state 7 cohorts / 456 samples (239 T2D, 217 control) | `stage10/table_01_cohorts.csv`; claim C03 |
| E5 | Missing sentence break: "…hypothesis-generating pattern**All three** Wang" | Fixed | baseline paragraph 7 |

### 2.1 An inverted hedge, restored

The superseded draft `Manuscript.docx` read "The exploratory candidates reported
here (Table 2) **are not put forward as validated biomarkers**." The submitted
`Manuscript-FINAL (2).docx` reads "The exploratory candidates listed in Table 2
**should be considered as putative biomarkers**." The submitted version inverted
the hedge. The revised manuscript describes no transcript as a biomarker,
putative or otherwise.
*Claim C27; confirmed by diffing the two drafts.*

---

## 3. Errors found and corrected inside this stage

These were caught by `scripts/manuscript/validate_manuscript_numbers.py` after
the first draft of the revised manuscript was written, and are listed because a
gate that catches nothing is not evidence of correctness.

| Draft error | Correction | How it was caught |
|---|---|---|
| "99 protein-coding and 7 lncRNA significant genes" with no qualifier | These are **distinct genes in the unadjusted model** (148 and 10 gene–method rows). The raw row counts are 186 and 14 | validator recomputed 186/14 from `padj_fe_stratum` and did not find them in the text |
| "removing the largest cohort (GSE221521)" | GSE221521 is **not** the largest cohort — GSE181143 has 130 samples to its 124. GSE221521 has the largest case group (74 T2D) and is the most influential cohort under leave-one-out, named as such for 87 of the significant rows | validator derived the largest cohort from `table_01_cohorts.csv` and got a different accession. **This also corrects a carried-forward inaccuracy in `docs/stage7_validation_report.md` §4.2, recorded as deviation B35** |
| "group sizes … from 74/50 down to 5/5" | From 130 samples (55 T2D / 75 control) down to 10 (5/5) | same check |
| "the adjusted model leaves only eight stable genes" | Eight **protein-coding** genes; twelve further genes outside the coding and lncRNA tracks also qualify, none of them an lncRNA | validator computed 20 distinct genes across all tracks |
| Reference for Szpigel et al. gave the title "…and β-cell apoptosis in diabetes" | Real title: "Lipid environment induces ER stress, TXNIP expression and inflammation in immune cells of individuals with type 2 diabetes" | reference builder read the title back from the cached Europe PMC record instead of accepting the typed one |
| Reference for Gudmundsdottir et al. listed authors who are not on the paper | Author list read from the cached record | same |
| "44 motifs significant against shuffled DNA" read from the wrong column | The `significant_shuffle` column is all-False by construction (deviation B32: its empirical p was floored at 1/(R+1)); the exact Poisson-binomial column is the shuffle-null result | validator found 0 where the Stage 9 report says 44, and the discrepancy traced to the column, not the number |

---

## 4. Additions

| Addition | Reviewer critique | Section |
|---|---|---|
| Minimum detectable effect size and power | 1 | §2.5, §3.2 |
| Four differential-expression methods, with per-cohort eligibility | 2 | §2.2, §3.1 |
| Deconvolution and composition-adjusted model | 3 | §2.6, §3.4 |
| Per-cohort covariate availability | 4 | §2.1, Table S1 |
| ComBat-seq pooled comparison | 5 | §2.4, Table S9 |
| HGNC identifier harmonisation and candidate disposition | 6 | §2.3, §3.5, Table 6 |
| Motif backgrounds, redundancy and TF expression | 7 | §2.8, §3.10 |
| GO / KEGG / Reactome enrichment with a restricted background | 9 | §2.8, §3.9 |
| Four tiers of positive control | 12 | §2.7, §3.7 |
| Replication-criterion simulation | 13 | §2.4, §3.8 |
| Leave-one-cohort-out stability; signature transfer | 14 | §2.8, §3.3, §3.6 |
| Thirty-one figures and sixteen tables with hashed provenance | 10 | `stage10_figure_table_audit.tsv` |

---

## 5. Terminology held to one meaning

whole blood ≠ PBMC · differential expression ≠ biomarker validation ·
association ≠ causation · motif occurrence ≠ binding or activity ·
enrichment ≠ mechanism · exploratory ≠ replicated · technical ≠ biological
positive control · **distinct genes ≠ gene–method–model rows**.

`tests/test_stage10.py` §6 asserts the prohibited phrases are absent and the
required disclosures are present, so this is enforced rather than merely
intended.

---

## 6. What was deliberately not changed

- **Authorship, author order, affiliations and corresponding-author details.**
  Out of scope without explicit author approval. Author contributions are left
  for the authors to complete rather than drafted.
- **The submitted DOCX.** Untouched; the revised manuscript is a new file.
- **The authors' own references 1–14.** Carried forward verbatim and renumbered
  consistently (the submitted version numbered two entries "4." and two "5.").
  Changing an author's citation is not Stage 10's call.
- **Stage 0–9 outputs.** Read only. The single exception is the correction to a
  parenthetical in `docs/stage7_validation_report.md` recorded as deviation
  B35 — noted in the deviations register, not silently edited away.
- **Funding and conflict-of-interest statements.** Unchanged.

## 7. Items requiring author input before submission

1. **"BIRTHS"** — an undefined acronym used in the baseline for the
   blood-insulin-resistance gene signature. It appears in both drafts, so it is
   the authors' own and is **flagged, not guessed**. (Claim C20.)
2. **The AI-use disclosure** is drafted but needs author confirmation and
   journal-specific wording.
3. **Author contributions** are not drafted.
4. **Figure placement** (which of the 31 committed figures are main-text) is a
   proposal; the audit records the proposal, not a decision.
5. **Claim C25** — "a class of molecules that has never been tested in such
   numbers or in the same way in this tissue" — could not be resolved from the
   committed evidence either way, and is left for the authors to support or
   drop.
6. **Claim C36** — the ethics statement sits under the Funding heading in the
   baseline; corrected in the revision, but the journal's required section
   order should be confirmed.
