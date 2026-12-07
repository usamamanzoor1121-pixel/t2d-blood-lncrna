# Stage tracker — Medvedeva scientific revision

Branch: `scientific-revision-medvedeva`. Last updated 2026-11-13 (Stage 9).
This is the single place to see what has actually run, versus what is planned.
Nothing is marked complete until it has executed, its outputs have been
inspected, and its tests pass.

Companion document: [`docs/revision_protocol.md`](revision_protocol.md) — the
dated protocol, the evidence-tier vocabulary, and the deviation log (every
departure from the plan with its date, reason and effect on results, including
the two identifier-handling defects that forced Stage 5 to be re-run twice).

| Stage | Status | Commit | Key outputs | Tests |
|---|---|---|---|---|
| 0. Repository audit | **Complete** | `408646c` | `docs/technical_audit.md`, `docs/scientific_gap_analysis.md` (+ verbatim-review addendum), `docs/implementation_roadmap.md`, `docs/review/medvedeva_review_2026-11.md` | n/a (documentation) |
| 1. Data validation | **Complete** | `11af195` | `docs/data_quality_report.md`, decision reports for the GSE185011 PBMC finding and CIBERSORTx access | Sample counts and headline statistics reconciled against run logs; 450/450 mapped samples' GEO-implied diagnosis matches the processed labels |
| 2. Four DE methods | **Complete** | `fe0f588` | 41 DE tables + 13 manifests in `results/revised/differential_expression/`, `docs/stage2_de_methods_report.md` | `tests/test_welch_equivalence.R` — R re-implementation reproduces the original Python/scipy pipeline to ~1e-15 on 4 cohorts |
| 3. GENCODE sub-biotype annotation + identifier harmonisation | **Complete** | `cd0868e` | `results/revised/annotation/` (gene + symbol annotation, harmonisation map, 822 split loci), `docs/stage3_annotation_report.md`, coverage-bias decision report | HGNC `prev_symbol` cross-check (H2AFY→MACROH2A1 confirmed from the authority, not recollection) |
| 4. Cell-composition deconvolution | **Complete** | `1fe700d` | `results/revised/deconvolution/` (xCell scores, PCA, adjustment-validity verdicts, before/after comparison), `docs/stage4_deconvolution_report.md` | Adjustment refused on stated statistical grounds for 3 of 8 cohorts; gene universes verified identical across all 13 before/after comparisons |
| 7a. Power / MDE analysis | **Complete** (part of Stage 7) | `1fe700d` | `results/revised/power/` | MDE solver validated against statsmodels to 1.8% where statsmodels is finite; monotonicity self-check over all 16 (ratio, power, alpha) combinations |
| **5. Hobotnica** | **Complete** | `32888a1`, `d057e96`, `3ddb9b3`, `11e963e` | `results/revised/hobotnica/` (180 in-sample analyses, 25 skipped-with-reason, 624 cross-cohort transfers ×2 metrics, 240 nested-CV folds, 28 selection-aware nulls, 12 covariate controls, 5 figures, `stage5_tables.md`), `docs/stage5_hobotnica_report.md` | `tests/syntax_check.R` (17/17 parse + 0 suspect globals), `tests/test_hobotnica_reference.R` (10 calibration checks), `tests/test_hobotnica_pipeline.R` (50 assertions), `tests/test_welch_equivalence.R`; `nested_cv.R --validate-full-fit` reproduces committed Stage 2 to **5.55×10⁻¹⁶** on all 6 validated cohort × method combinations |
| **6. Revised meta-analysis** | **Complete** | `a80ddf4`, `f8bebb0`, `eb7d474` | `results/revised/meta_analysis/` (3 tracks x 5 methods x 2 models, 4 criterion variants, candidate dispositions, overlap/Jaccard, PBMC sensitivity, pooled ComBat-seq, 7 figures, `stage6_tables.md`), `docs/stage6_meta_analysis_report.md`, `docs/stage6_design.md` | `tests/test_stage6_meta.py` (59 assertions: identifier harmonisation incl. the H2AFY/TTLL11-IT1/USP12-AS2/BRWD1-IT2 regressions, duplicate prevention, biotype, coverage, concordance, exact binomial, effect-size synthesis, missing-cohort handling, BH, tissue eligibility, and the edgeR unsigned-F regression) |
| **7b. Positive control, simulation, LOCO** | **Complete** | `910dba6`, `94b265b`, `486d6cb` | `results/revised/stage7/` (positive-control selection + 4 tiers, sex contrast, simulation parameters/performance across 10 scenarios at 2,000 genes x 1,000 replicates, LOCO summary, stability classification, candidate stability, 7 figures, `stage7_tables.md`), `docs/stage7_validation_report.md`, `docs/stage7_design.md` | `tests/test_stage7.py` (45 assertions); LOCO synthesis reproduces committed Stage 6 to a relative 5e-6 (the 6-significant-figure storage bound) |
| **8. Functional enrichment** (motif re-run **not** done) | **Complete for the enrichment half**; motif re-run **open** | `0af04fb`, `0b75f8b`, `7862015` | `results/revised/stage8/` (12 required tables + 5 diagnostic tables, 48 enrichment combinations over 3,351 tested terms, rank-based complement, 6 figures, `stage8_tables.md`, curated external evidence with its full retrieval cache manifest), `docs/stage8_enrichment_report.md`, `docs/stage8_design.md` | `tests/test_stage8.py` (86 assertions: hypergeometric vs Fisher vs a hand-computed p, BH vs statsmodels, GO true-path propagation on a hand-built ontology incl. alt_id/obsolete/cycle, the 82→60 collapse, background construction, lncRNA coordinate recomputation, disposition recomputation, and a verbatim check of every cited quote against its retrieved record) |
| **9. Motif re-run, statistical validation, interpretation** (resolves B29) | **Complete** | `6fe890a`, + this stage's implementation/results/docs commits | `results/revised/stage9/` (Track A exact reproduction, 12 required tables, 6 figures, the committed promoter sequence cache, curated TF evidence), `docs/stage9_motif_report.md`, `docs/stage9_motif_audit.md`, `docs/stage9_manuscript_changes.md` | `tests/test_stage9.py` (82 assertions: the 82-rows-vs-60-genes distinction, CAMP/MMP8 removal, coding/lncRNA separation, strand-aware window arithmetic, agreement between the original and vectorised scanners to 2e-16, shuffle composition invariants and determinism, Poisson-binomial against the binomial and brute-force enumeration, BH against statsmodels, redundancy clustering, Track A row-for-row reproduction, unmapped-gene accounting, deterministic ordering, and verbatim quote checking) |
| 10. Supplementary tables + figures | Not started | — | — | — |
| 11. Manuscript rewrite | Not started | — | — | — |
| 12. Final verification + disclosures | Not started | — | — | — |

## Established scientific decisions now in force

| Decision | Where recorded | Applied from |
|---|---|---|
| **GSE185011 is PBMC**: excluded from the whole-blood primary analysis, retained only as a separately labelled PBMC sensitivity analysis, never pooled | `docs/decision_reports/gse185011_pbmc_tissue_mismatch.md` | Stage 5 onward (`WHOLE_BLOOD_COHORTS` in `scripts/lib/cohort_io.R`) |
| **Identifier harmonisation before cross-cohort replication**: deprecated symbols resolved to current HGNC symbols; Ensembl-only loci retained and flagged; ambiguous/unresolved kept and flagged, never guessed; auditable map retained | `docs/stage3_annotation_report.md` Part C, `results/revised/annotation/symbol_harmonisation_map.csv` | Stage 5 onward |
| **Replication reporting**: coverage-stratified; report contributing-cohort count for every gene; report directional concordance with the exact binomial probability under the correct chance expectation; 3/3 agreement is not strong evidence on its own; no arbitrary concordance weighting without simulation justification | `docs/decision_reports/meta_analysis_coverage_bias.md` | Stage 6 (criterion), Stage 5 (coverage reporting) |
| **CIBERSORTx**: unavailable (no licence/Docker); xCell v1 used instead, with its neutrophil-containing panel, and the substitution disclosed | `docs/decision_reports/cibersortx_access.md` | Stage 4 |
| **Enrichment background is the eligible universe, never the genome**: the primary background is the 13,220 protein-coding genes with a Stage 6 Track A result (unadj, k≥3). A whole-genome background is run only to quantify its distortion, and a term significant only against it is reported as an artefact | `docs/stage8_design.md` §2, `docs/stage8_enrichment_report.md` §3 | Stage 8 onward |
| **A significant term is not a finding until it passes three diagnostics**: leave-one-gene-out, leave-one-HGNC-gene-family-out, and redundancy clustering of terms sharing the same input genes | `docs/stage8_design.md` §4, `scripts/enrichment/diagnostics.py` | Stage 8 onward |
| **A motif match is a sequence observation, never transcription-factor activity**: enrichment is tested against real promoters (not only shuffled DNA), motif models are clustered for redundancy before being counted as findings, and a factor's expression in the tissue is checked before any regulatory language is used | `docs/stage9_motif_report.md` §5, §9, §13 | Stage 9 onward |
| **No reference is cited that was not retrieved**: every external claim is keyed to a cached record, the evidence-table build fails on an unretrieved PMID, and the test suite checks each quote verbatim against its record | `docs/stage8_design.md` §7, `scripts/enrichment/build_external_evidence_table.py` | Stage 8 onward |
| **"1kachenko"**: unresolved editorial discrepancy, not investigated further, not a blocker, no analysis changed on its basis | `docs/decision_reports/manuscript_provenance_1kachenko.md` | n/a |

## Calibration facts that constrain interpretation

- A chance-level Hobotnica H-score on the installed implementation is
  **~0.501, not 0** (the package README's description does not match its code).
  H is therefore only ever read against its own matched empirical null, and only
  within a cohort, because H depends on group sizes.
- The meta-analysis had power **0.048** at Cohen's d = 0.3 (a 1.20-fold change)
  and **0.678** at d = 0.5 (1.36-fold) against a genome-wide threshold, while the
  manuscript's own candidate effects span d ≈ 0.3–0.8. The null is therefore
  uninformative below roughly 1.3-fold and informative above roughly 1.6-fold.
- Cell-composition adjustment removes **75–98%** of within-cohort DE signal,
  almost identically for coding (88.0%) and non-coding (89.7%) genes.
- **No gene reaches FDR significance under the published criterion** in any of
  its four variants — unchanged from the original manuscript. What changes is
  the candidate list: the uncorrected-p pool falls 68 → 47 (−31%).
- **The original analysis's two highest-ranked genes were artefacts.** H2AFY
  (rank 1) was a symbol-vintage split; ENSG00000261799 (rank 2) depended on the
  PBMC cohort for its third contributing study.
- **Pooling drives almost everything.** Same 6 cohorts, same 7,942 genes, same
  BH family: 723 significant genes pooled without correction, 59 after
  ComBat-seq, **0** when cohort is modelled as a fixed effect.
- **Two original candidates looked consistent in Stage 6 — and neither survived
  Stage 7.** GABPB1-AS1 (lncRNA, significant under 3 methods, positive in all 7
  cohorts, *I²* = 0–10%) is significant in only **2 of 7** leave-one-out
  analyses; ZBED3 (all 7 cohorts, *I²* = 0%, BH 0.0501) in **3 of 7**.
  Directional consistency across cohorts and robustness to cohort removal are
  different properties, and these genes have the first without the second.
  Neither is a validated biomarker.
- **The machinery is validated**: all 9 sex-differential genes recover with the
  correct direction and unanimous concordance (XIST −8.97, Y-linked +6.5 to
  +8.7). This validates normalisation, DE, the derived SE and the pooling — and
  nothing about T2D biology.
- **One externally established T2D signal IS recovered, at set level only**: the
  IMI-DIRECT neutrophil granule module (n=2,916) shifts coherently up in T2D
  (14/14, 15/15, 13/14 by method; 0 of 2,000 random sets match), while only
  CAMP and MMP8 are individually significant.
- **Under cohort-specific confounding the primary synthesis returns 58% false
  discoveries** (Stouffer 41%); only a directional-concordance gate holds, at
  14%, and it is structurally blind below 6 cohorts — where 75.7% of evaluable
  lncRNAs sit. For the lncRNA track no single replication criterion is reliable.
- **No gene in any track is "highly stable"** to leave-one-cohort-out. Removing
  the largest cohort (GSE221521) multiplies discoveries tenfold and replaces
  ~90% of the list. **GABPB1-AS1 is significant in only 2 of 7** leave-one-out
  analyses — a material correction to the Stage 6 narrative.
- **No signature transfers between cohorts.** 624 cross-cohort transfers give a
  mean separation fraction of −0.0015, with 50.8% above their own matched null
  (exact binomial p = 0.72 against a coin flip) — unchanged under a second
  distance metric. In-sample separation is instead predicted by cohort size
  (Spearman ρ = −0.929, exact permutation p = 0.0067).
- **The matched random-gene-set null is too permissive used alone**: 180/180
  in-sample analyses pass it, but only 5/28 survive a selection-aware null that
  re-runs the gene ranking on permuted labels. GSE280402's H = 0.923 is *below*
  its own selection-aware null mean of 0.935.
- **The common whole-blood gene space retains 40.7% of protein-coding genes but
  1.8% of lncRNAs** (94 of 5,110). Cross-cohort conclusions about lncRNAs
  specifically are correspondingly weak — most could not be evaluated at all.
- **Stage 7's "82 moderately stable protein-coding genes" is a count of
  (gene, method, model) ROWS. The distinct-gene count is 60.** The same applies
  to every cell of that table (lncRNA 1 row = 1 gene; `other` 13 rows = 7 genes;
  protein-coding cohort-dependent 31 rows = 28 genes). Only **3 of the 60** are
  moderately stable under all four DE methods and **45 of 60** under exactly
  one, so the set is a union over methods, not a consensus.
- **One enrichment finding survives every diagnostic**: the 60-gene set is
  enriched for **neutrophil / secretory granule** components (GO:CC *specific
  granule lumen*, 5 genes, 18.1×, BH 4.9×10⁻⁴; Reactome *Neutrophil
  degranulation*, 9 genes, 4.5×, BH 8.4×10⁻³). It survives excluding IEA
  annotations and is neither single-gene nor single-family driven.
- **That finding is NOT independent of the Stage 7 PC-B control.** S1 shares
  CAMP and MMP8 with PC-B's canonical members; removing those two leaves
  **1 of 18** terms below BH 0.05. Treat it as one observation seen twice, not
  as replication.
- **Background choice changes the answer.** The same 60 genes give 4/13/1
  significant GO:BP/GO:CC/Reactome terms against any defensible background, and
  34/17/16 against all GENCODE protein-coding genes. A whole-genome background
  would have manufactured most of the result.
- **A term count is not a finding count.** Gene set S2 returns 136 significant
  Reactome pathways which collapse to 22 clusters; 112 of them contain the same
  three replication-dependent histone genes and 117 are flagged
  single-family-driven. Leave-one-gene-out cannot detect this.
- **No KEGG and no GO:MF term survives correction** for the primary gene set.
- **Of the 10 original manuscript candidates, 0 are retained as exploratory**:
  1 retained with major qualification (GABPB1-AS1), 6 not independently
  replicated, 2 not evaluable, 1 identifier artefact. None is a member of any
  term that survived correction.
- **The only moderately stable lncRNA in the project (BAIAP2-DT) has no
  functional study in any tissue** — its retrieved literature is three
  TCGA-derived prognostic signatures. LINC02044 and ENSG00000261799 have no
  retrieved record naming them at all.
- **The published motif result reproduces exactly — and does not survive being
  tested.** All 90 rows of `promoter_motif_hits.csv` re-derive with identical
  scores and positions. But the original workflow contains **no background, no
  null model, no p-value and no multiple-testing correction**, so "enrichment"
  was never computed.
- **Motif matches of that kind are abundant, not notable**: 58–80 of the 769
  HOCOMOCO v11 motifs clear the same 0.85 threshold in **every** promoter
  scanned (7.5–10.4% of the database), in protein-coding, lncRNA and pseudogene
  promoters alike. Mean 76.8 (10.0%) across the 60-gene set. Even at a 0.95
  threshold, 3.5% of the database still matches an average promoter.
- **The background decides the answer.** For the 60-gene set, **44** motifs are
  significant against dinucleotide-shuffled DNA and **0 against 200 real
  promoters** (hit fraction 0.403 vs 0.382, averaged over those 44 motifs; 0.100
  vs 0.101 over the whole 769-motif database). All shuffle-significant motifs
  across the larger sets vanish against real promoters.
  *(Corrected 2026-11-14 during Stage 10 QC: this line had carried the
  pre-B33-fix figures 43 and 0.406/0.386. `docs/stage9_motif_report.md` and
  `results/revised/stage9/motif_enrichment_results.tsv` have always held 44 and
  0.403/0.382; only this summary line was stale. No result file is altered.)*
- **The manuscript's headline motif is one of the commonest in the database**:
  the NR1H4 model is present in **72.5%** of background promoters, VDR in 73.0%.
- **PPARA, NR1H4 and VDR are one motif, not three** — a single PWM-similarity
  cluster (7 models, 4 factors incl. RORG, correlation ≥0.80) sharing the
  nuclear-receptor half-site.
- **Two of the four named factors are absent from the tissue**: NR1H4 (FXR) has
  a GTEx whole-blood median of **0.00 TPM**, tied last of 54 tissues (liver
  39.1); PPARA **0.71 TPM, lowest of 54**. VDR (7.3) and HIF1A (63.3) are
  expressed.
- **An empirical permutation p cannot reach significance here**: at 50
  replicates the floor is 0.0196 and, over a 769-motif BH family, the best
  attainable adjusted p is 15.08. The unfloored Poisson-binomial statistic is
  what the Stage 9 conclusions rest on (deviation B32).
- **Motif analysis adds nothing to the Stage 8 granule finding** and cannot
  validate it: the granule set yields 0 enriched motifs against shuffled DNA
  with or without CAMP and MMP8.
- **LINC02044's exclusion is externally corroborated**: dropped for failing
  `filterByExpr` in every cohort, its GTEx v8 whole-blood median is 0.046 TPM.

---

## Stage 10 — Integrated manuscript revision, synthesis and reviewer response

**Status: complete.** Synthesis and editorial QC only; no new exploratory
analysis. Design committed at `26d4b2c` before any manuscript editing.

**Deliverables** under `results/revised/stage10/`: `manuscript_revised.docx`,
`response_to_reviewer.docx`, `supplementary_tables.xlsx`, four audit tables
(claims, figures/tables, references, reviewer mapping), `table_01_cohorts.csv`,
`stage10_change_log.md`, `stage10_final_quality_report.md`. Markdown working
copies in `docs/`.

**The submitted manuscript is unmodified** — asserted byte-identical to its
committed version by `tests/test_stage10.py` §1. The revised manuscript is a
new file.

### What the revision concluded

- The **published criterion's null is confirmed** and survives every reanalysis:
  0 of 15,096 evaluable genes, in all four criterion variants, after identifier
  harmonisation and after excluding the PBMC cohort.
- A **fixed-effect synthesis with BH within coverage stratum** does return
  **99 protein-coding and 7 lncRNA distinct genes** in the unadjusted model
  (148 and 10 gene–method rows) — a different, more sensitive estimator, not a
  contradiction.
- **No gene in any track is stable** to leave-one-cohort-out removal. 60
  distinct protein-coding genes are moderately stable (82 gene–method rows);
  one lncRNA is (BAIAP2-DT).
- **Cell composition is measured, not resolved**: adjustment removes 75–98% of
  within-cohort signal and leaves 8 stable protein-coding genes and no lncRNA.
- The **motif interpretation is withdrawn**; the **granule enrichment is not
  presented as independent replication**; the **TXNIP positive-control failure**
  and the **absence of any lncRNA positive control** are both disclosed.

### Claim and reviewer accounting

42 baseline claims audited: 15 supported, 15 contradicted, 9 partially
supported, 3 unresolved and flagged for the authors (23 revise, 10 qualify,
6 retain, 3 remove). All 15 reviewer critiques answered point by point:
**12 fully addressed, 3 partially** (cell composition, covariate availability,
positive control), each with its gap stated.

### Errors corrected

Four factual errors in the submitted manuscript, including a claim of genes
"significantly associated with **survival**" where no survival analysis exists,
two mutually contradictory candidate lists, and a hedge the submitted draft had
**inverted** from an earlier draft's "are not put forward as validated
biomarkers" to "should be considered as putative biomarkers". Two citation
errors and seven numerical errors in the first revised draft were caught by
`scripts/manuscript/validate_manuscript_numbers.py`; one of those corrected a
carried-forward parenthetical in the Stage 7 report (**deviation B35**).

### Validation

33 of 33 machine-checkable numerical claims re-derived from committed outputs.
Regression suites, project environment, zero failures and zero skipped:
Stage 6 **59**, Stage 7 **45**, Stage 8 **86**, Stage 9 **82**, Stage 10
**146**, plus all four R suites.

**Ready for author review; not for submission** — seven items need author
input, listed in `stage10_final_quality_report.md` §6.

---

## Stage 11 — Author review, final sign-off and submission preparation

**Status: complete. Overall project status: `PENDING_AUTHOR_DECISIONS`.**
Finalisation and governance only; no new exploratory analysis, nothing
submitted, no remote configured.

**Deliverables** under `results/revised/stage11/`: `stage11_initial_inventory.md`,
`stage11_author_decision_register.tsv`, `stage11_scientific_signoff_checklist.md`,
`stage11_editorial_change_log.md`, `stage11_reference_final_audit.tsv`,
`stage11_asset_final_audit.tsv`, `stage11_submission_package/` (45 files),
`stage11_validation_report.md`, `stage11_final_status.md`,
`stage11_manifest.sha256` (65 entries, verifies clean with `sha256sum -c`).

### Five discrepancies found by inspecting the repository rather than trusting
### the Stage 10 report

- **The nested cross-validation result was omitted from the manuscript and the
  reviewer response entirely.** It is the one *positive* result in the project:
  240 folds across the 3 eligible cohorts, mean held-out separation **+0.026**,
  **+0.056** in GSE114192, 85 of 240 folds BH-significant, 4 cohorts ineligible
  at minimum group sizes of 8/5/10/25. Now reported in both documents with its
  three qualifications — small magnitude, non-exchangeable folds, and an
  ordering that runs *against* a biological reading.
- **The 1.8% lncRNA retention figure was missing** (94 of 5,110, against 40.7%
  — 7,726 of 18,975 — for protein-coding, and 0 of 8,181 unannotated), hiding
  that the transfer analysis is effectively a test of protein-coding signatures.
- **Method coverage was stated inaccurately.** limma-trend ran in only one
  whole-blood cohort and cannot be synthesised, so **GSE184050 contributes
  Welch's t-test alone**; the earlier wording implied otherwise.
- **The original candidates' dispositions were absent from the text.** All ten
  are now stated, GABPB1-AS1's in full: significant under three of four methods
  unadjusted, significant in only **1–2 of 7** leave-one-out analyses,
  **cohort-dependent**, and **not significant under composition adjustment**.
- **Claim-audit row C20 overstated the absence of BIRTHS provenance.** The
  12-gene list is in `03_report_top_hits.py` and `RESULTS_SUMMARY.md` attributes
  the score to "the earlier, now-corrected AD×T2D project". Split into AD-01
  (the acronym, still unestablished) and **AD-08 (the attribution)**.

### Editorial defects found by the new consistency gate

Eleven of the thirteen proposed main-text assets were **cited nowhere** in the
manuscript, and the supplement was **never referenced**. Both are
rejection-grade and invisible when the document and the asset inventory are
checked separately. Twelve citation edits closed them. A thirteenth finding:
reference 9 is in the bibliography and cited nowhere (**AD-10**).

### Author decision register

**Ten decisions, all `PENDING_AUTHOR`, none answered here.** Seven carry an
evidence-grounded recommendation; none carries a decision, and both the builder
and `tests/test_stage11.py` assert that a pending row cannot hold a resolution.
The two that gate the rest are **AD-08** (a possible misattribution of a gene
set in a published paper) and **AD-07** (target journal). "BIRTHS" was not
expanded: the expansion is in no committed file and was not inferred or looked
up externally.

### Validation

59 of 59 numerical claims re-derived from committed outputs (up from 33); 15 of
15 consistency checks; **503 Python assertions across six suites with zero
failures, zero skipped and zero warnings** — Stage 6 **59**, Stage 7 **45**,
Stage 8 **86**, Stage 9 **82**, Stage 10 **146**, Stage 11 **85** — plus all
four R suites. The submitted manuscript remains byte-identical to its committed
version (sha256 `7b3960ac…`), asserted at every generation step.

**Next action: the authors resolve AD-08 and AD-01, then AD-07.** See
`stage11_final_status.md` §7.

---

## Stage 12 — Author decision resolution and evidence review

**Status: complete. Project status: `PENDING_AUTHOR_DECISIONS`** (unchanged from
Stage 11 — this stage prepared the decisions rather than making them, which is
the correct outcome for it). **No author decision was supplied**, so none was
recorded and no decision-dependent change was made.

**Deliverables** under `results/revised/stage12/`:
`stage12_priority_author_decisions.md` (AD-08/AD-01 in full),
`stage12_remaining_decision_briefs.md` (the other eight),
`author_consultation_package/` (9 self-contained files),
`stage12_decision_capture_register.tsv`, `stage12_editorial_change_log.md`,
`stage12_validation_report.md`, `stage12_final_status.md`,
`stage12_manifest.sha256`, `reference_cache/`.

### The BIRTHS investigation

Searched every `.py`, `.R`, `.md`, `.tsv` and `.csv` file and every commit
message in the full history. **The expansion appears nowhere**, and no external
search was performed, because an expansion found elsewhere is not evidence
about what these authors meant. What the repository does establish:

- the 12-gene list is committed (`03_report_top_hits.py` lines 33–34, present
  since the initial commit);
- `RESULTS_SUMMARY.md` attributes the *score* to "the earlier, now-corrected
  AD×T2D project" and separately cites "the earlier AD×T2D audit's finding for
  GSE221521" — an internal analysis of this same cohort, not an external
  publication;
- a **second** undefined abbreviation, **BRS**, exists (one occurrence, never
  defined), now surfaced;
- Stage 8's literature fetch covers **0 of these 12 genes**, so option A has no
  support in the repository.

It also surfaced a possibility the Stage 11 register had merged: the twelve
genes may be individually literature-nominated while the **named set** is the
authors' own — which would make the submitted manuscript's "an established
literature biomarker gene set" wrong in a specific, fixable way.

### The one correction made

**§3.11 was the only subsection never re-derived from the revised analysis**,
and it reported the original eight-cohort p-values as though they were the
revision's. Under the revised whole-blood analysis: **nine of twelve** panel
genes are evaluable (CCL2, IL10, PPARGC1A are not); **S100A8 does reach
nominal significance** (p = 0.045), so "none … reached nominal significance"
was false; TPCN1's revised values are p = 0.0071, **padj = 0.483**; SHANK1 is
not evaluable. **No conclusion changed** — no gene in either panel reaches FDR
significance under any of the three analyses (lowest adjusted p 0.052, PC).
Both number sets are now labelled. Thirteen new gated checks prevent a
recurrence.

Stage 10's claim-audit row C19 had marked these figures `supported` — which
they are, *as the original analysis's values*. The audit checked that the
baseline reported its own analysis correctly, not that the revision reported
the revision's.

### Deliberately not done

The §3.11 author query (stays until AD-01/AD-08 are answered) · expanding
BIRTHS · the AD-05 hedge (recommended and drafted, final choice left to the
authors per the brief) · removing or re-placing reference 9 (the authors'
citation) · affiliations (require author approval) · anything
decision-dependent.

### Validation

**613 Python assertions across seven suites, 0 failures, 0 skipped, 0
warnings** — Stage 6 **59**, 7 **45**, 8 **86**, 9 **82**, 10 **146**, 11
**85**, 12 **110** — plus four R suites. Numerical gate **72 of 72** (up from
59); consistency **15 of 15**. Both manifests verify clean with `sha256sum -c`
(Stage 11 65/65, Stage 12 25/25). The submitted manuscript remains
byte-identical (sha256 `7b3960ac…`).

**Next action: the authors answer AD-08 and AD-01, then AD-07.** Start at
`results/revised/stage12/author_consultation_package/01_DECISION_SUMMARY.md`.

---

## Stage 13 — Author decision integration and final manuscript freeze

**Status: complete. Project status: `PENDING_AUTHOR_DECISIONS`.**

The author's completed response was located as a modification to
`RESPONSE_TEMPLATE.md` (committed blank at `a241209`), sha256 `a7ff8722…`,
completed by **Usama Manzoor (first author), 14-11-2026, on behalf of all
authors**.

### The headline

**The authors accept the null-result framing** (response L131). That closes
Stage 11 sign-off item **A29** — the one open item no amount of evidence could
settle.

### Resolved, author-confirmed (7)

Framing · AD-01 (acronym removed) · AD-04 (7 figures, 6 tables accepted) ·
AD-05 ("to our knowledge" added) · AD-06 (journal-neutral) · AD-09 (ethics
confirmed) · AD-10 (reference 9 kept, cited beside DESeq2, metadata upgraded to
*Genome Biology 2010;11(10):R106*) — **the reference audit now reports 32 of 32
cited; no orphan reference remains**.

### Not resolved, and why

- **AD-08** — options A, B and C all **left unticked**; the only input was
  "leave it." on the un-ticked *Other* line. Three readings, one of which would
  restore a claim the evidence contradicts. The author query is retained
  verbatim and no provenance claim is published.
- **AD-02** — the supplied contributions name **"Haseeb raza", who is not in
  the submitted author list** (Usama Manzoor, Ayesha Khalid, Yulia A.
  Medvedeva) and has no supplied affiliation. Integrated as written, with the
  authorship question flagged, not decided.
- **AD-07** — "Not yet decided", which keeps AD-03 and AD-06
  journal-dependent.
- **BRS** — answered "unsure". Not expanded; appears only in a module docstring
  and in no manuscript text.
- **AD-11** *(new)* — the review answered was an **internal pre-submission
  review by co-author 3**, documented in the review file's own header, and the
  response document did not say so. One sourced sentence was added; whether the
  document accompanies a submission is for the authors.

### Validation

**854 Python assertions across eight suites, 0 failures, 0 skipped, 0
warnings** — Stage 6 **59**, 7 **45**, 8 **86**, 9 **82**, 10 **152**,
11 **85**, 12 **115**, 13 **230** — plus four R suites. Numerical gate **72 of
72**; consistency gate **22 of 22**. Six checks were moved from the pre- to the
post-decision state, each replacement strictly stronger; none weakened.

### Freeze

`results/revised/stage13/final_submission_package/` — 67 files,
journal-neutral, with **each declaration labelled by status** and two marked
`NOT FINAL`. Manifest `stage13_manifest.sha256`, 83 entries, verifies clean.
The Stage 11 package is preserved as a superseded snapshot; the Stage 12
manifest is deliberately not rebuilt and its five-file drift is pinned by an
assertion. The submitted manuscript remains byte-identical (sha256
`7b3960ac…`).

**Next action: the authors answer AD-08 (one of A/B/C), AD-02 (Haseeb Raza's
status) and AD-07 (journal).** See `stage13_final_status.md`.
