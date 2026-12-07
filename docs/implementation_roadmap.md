# Implementation Roadmap — Scientific Revision (Medvedeva review)

Date: 2026-11-11. Adapted from the user's Part 7 staged-execution plan and Part 5.2
directory architecture, corrected against what the audit (`docs/technical_audit.md`,
`docs/scientific_gap_analysis.md`) actually found on disk.

## Guiding constraints carried into every stage

- Original pipeline/outputs/manuscript are **never overwritten** — all new work is
  additive, landing in new files/directories.
- No fabricated numbers, ever. A blocked analysis is documented as blocked, not
  silently skipped or faked.
- No push to any git remote without explicit user authorization. No OSF
  registration claimed unless actually performed by the user.
- CIBERSORTx requires a user-provided account/credential; until/unless provided,
  the disclosed xCell+LM22+neutrophil-surrogate fallback is the working default.
- Every new analytical component ships with: a documented expected input/output, at
  least one automated test, and a short validation note.

## Repository restructure (adapting Part 5.2 to reality)

```
T2D_lncRNA_Standalone/
├── 00-05_*.py, main.nf, nextflow.config     # UNCHANGED — original pipeline, preserved
├── data/                                     # UNCHANGED — original outputs, preserved
├── docs/
│   ├── technical_audit.md                   # done (this session)
│   ├── scientific_gap_analysis.md           # done (this session)
│   ├── implementation_roadmap.md            # this file
│   ├── data_quality_report.md               # next
│   ├── methods_documentation.md             # Stage 10/11
│   ├── validation_report.md                 # Stage 12
│   ├── ai_assistance_disclosure.md          # Stage 11
│   └── decision_reports/                    # one file per author-decision item
├── protocol/
│   ├── analysis_protocol.md
│   └── deviation_log.md
├── analysis/
│   ├── original/                            # symlink-free copy of what 00-05 already produced, timestamped, read-only in spirit
│   ├── revised/
│   ├── sensitivity/        (pooled comparison, LOCO)
│   ├── simulations/        (Stouffer benchmarking)
│   ├── positive_control/
│   ├── deconvolution/
│   └── hobotnica/
├── results/
│   ├── revised/
│   ├── supplementary/      (S1-S14, each a programmatically generated CSV/XLSX)
│   ├── figures/
│   └── reports/
├── scripts/
│   ├── differential_expression/  (deseq2.R, edger.R, limma_voom.R — Welch's stays in 02_meta_analysis_deg.py)
│   ├── deconvolution/
│   ├── hobotnica/
│   ├── meta_analysis/      (pooled_combat_seq.R, leave_one_cohort_out.py)
│   ├── power_analysis/
│   ├── enrichment/
│   ├── simulations/
│   ├── validation/         (positive_control.py)
│   └── reporting/          (build_supplementary_tables.py)
├── pipeline/
│   └── modules/            (new Nextflow DSL2 modules, imported into an extended main.nf)
├── tests/
│   └── (pytest for Python components, testthat for R components)
└── manuscript/
    ├── Manuscript-REVISED-Dr-Medvedeva.docx
    └── manuscript_revised.md
```

Rationale for deviations from the user's literal Part 5.2 listing: `original/` under
`analysis/` would otherwise duplicate the already-existing `data/` tree; it is kept as
a thin provenance pointer (a dated README + hash manifest of the existing `data/`
tree) rather than a physical copy, to avoid 400+ MB of duplication for no scientific
benefit. Everything else follows the suggested layout directly.

---

## Stage-by-stage plan

### Stage 0 — Repository audit (THIS SESSION)
**Status: done.** `docs/technical_audit.md`, `docs/scientific_gap_analysis.md`, this
file. Branch creation and first commit are the immediate next action (see "Next
concrete actions" below).

### Stage 1 — Data validation
Deliverable: `docs/data_quality_report.md`.
- Finish the clinical-metadata field inventory (extend the series-matrix grep in
  `docs/technical_audit.md` §2.4 to the 3 cohorts not yet checked there: GSE154881,
  GSE185011, GSE280402; also check GSE221521's `.xls` supplementary file and
  GSE114192's extracted per-GSM tar for fields not visible in the series matrix).
- Re-verify expression-matrix dimensions/missingness per cohort (quick pandas
  `.shape`/`.isna().sum()` pass — not yet done in this audit beyond the log-derived
  sample counts).
- Document the GSE184050 baseline/follow-up selection logic's own disclosed
  limitation (`01_parse_cohorts.py`'s comment admits it infers baseline by column
  order parity, not an explicit per-column timepoint tag) as a named, re-confirmed
  risk, not a new finding — already flagged in the current manuscript's own
  Limitations §4.1(5).

### Stage 2 — Differential expression (4 methods)
- Stand up WSL R environment: `BiocManager::install(c("DESeq2","edgeR","limma"))`
  (confirmed-reachable CRAN/Bioconductor mirrors; expect real wall-clock time for
  compilation, schedule accordingly, do not assume instant).
- Per-cohort eligibility table first (which of the 4 methods validly applies to
  which cohort's actual data type), written down before any code runs — this *is*
  Issue 2's "where a method cannot validly be applied, document the reason."
- Implement DESeq2/edgeR on the cohorts with real raw integer counts
  (GSE221521, GSE280402, GSE154881, GSE153315, GSE181143, GSE114192 — 6 of 8,
  pending Stage 1 confirming GSE114192's per-sample files are genuinely raw counts
  and not already normalised).
- Implement limma-voom similarly where raw counts exist; for the 2
  already-normalised cohorts (GSE185011 FPKM, GSE184050 "normcounts"), use limma on
  log-transformed values directly (voom's own count-specific variance model is not
  valid there) — documented as a disclosed per-cohort deviation, not a silent
  workaround.
- Welch's t-test: no new code, already exists.

### Stage 3 — Gene annotation (GENCODE v44 enrichment)
- Extend `00_fetch_reference.py`'s GTF parser to also capture seqname/start/end/
  strand and (where present) `gene_type`-derived sub-biotype classification logic
  (antisense/intergenic/intronic/sense-overlapping/pseudogene/protein-coding),
  computed deterministically from the GTF's own transcript/exon coordinates, not
  guessed from gene names.

### Stage 4 — Cell-composition analysis
- Default path: xCell (R, CRAN/Bioconductor) + LM22 reference + the 3-gene
  neutrophil surrogate score, explicitly labelled approximate throughout.
- PCA on the resulting composition matrix; collinearity/VIF check before accepting
  any PC as a DE covariate; a written go/no-go note per cohort (sample size vs.
  model degrees of freedom) rather than blanket-adding covariates everywhere.
- Before/after comparison against Stage 2's DE results, reported separately for
  coding and non-coding candidates.
- CIBERSORTx: deferred to a decision report (`docs/decision_reports/
  cibersortx_access.md`), produced this stage, not blocking the stage's completion.

### Stage 5 — Hobotnica
- Clone `lab-medvedeva/Hobotnica-main`; read its README/vignette/test suite before
  writing any wrapper (explicit instruction, Part 3).
- Signature generation across {DESeq2, edgeR, limma-voom, Welch's} × {50, 100, 200,
  500, full-padj<0.05} per cohort, using Stage 2's outputs.
- H-score + empirical permutation testing (start at 10,000 permutations, documented
  seed, adaptive increase only where a p-value lands near a decision boundary and
  needs finer resolution); BH-correction within cohort; finite-sample correction for
  any permutation p-value that would otherwise round to 0.
- Pre-specified selection rule exactly as given in Part 3.3; explicit "no qualifying
  signature" outcome supported, not forced.
- Sex/age covariate negative controls where metadata (Stage 1) permits.

### Stage 6 — Meta-analysis extensions
- Re-run the existing Stouffer pipeline per selected Hobotnica signature (not just
  the original Welch's-only gene list).
- Pooled ComBat-seq sensitivity analysis (Issue 5) as a separate, clearly-labelled
  comparison — never replacing the primary per-cohort design.

### Stage 7 — Power and robustness
- Power/MDE calculations (Issue 1).
- Positive control (Issue 12) — literature search for a genuinely externally-
  validated T2D whole-blood signature comes first; if none is found that meets the
  review's own bar, document that explicitly rather than substituting Tkachenko et
  al.'s own (not independently validated) 5-gene list.
- Pooled-vs-independent comparison write-up (uses Stage 6 output).
- Stouffer-method simulation benchmark (Issue 13).
- Leave-one-cohort-out ×8 (Issue 14), run against both the original Welch's result
  and (once available) each new method's result.

### Stage 8 — Functional interpretation
- GO/Reactome enrichment on the reproducible coding intersection; cautious,
  separately-labelled lncRNA interpretation; correct background universe (39,541
  tested genes, not whole-genome).
- Motif re-run against the Stage 3/Issue-6-corrected candidate list; biotype-split
  table.

### Stage 9 — Reproducibility artifacts
- All 14 supplementary tables, generated only from already-computed files
  (`scripts/reporting/build_supplementary_tables.py`).
- Figures 1-13 per Part 10 (main-text subset chosen once results are known — not
  pre-selected now, since the review explicitly says either outcome is informative
  and the figures should follow the evidence).

### Stage 10 — Manuscript revision
- Rewritten only after Stages 1-9 produce real numbers; abstract/results/discussion/
  conclusions text is derived from, and cross-checked against, the supplementary
  tables (Issue 15's audit requirement) before being considered final.

### Stage 11 — Final verification
- Clean-environment re-run where practical; `docs/validation_report.md`;
  `docs/ai_assistance_disclosure.md` drafted for the user's review against the
  target journal's actual AI policy (not assumed).

---

## Immediate next concrete actions (this session, in order)

1. Create branch `scientific-revision-medvedeva` off `main` (Part 12) — not yet
   done; will be done immediately after this file is written, before any further
   content changes.
2. Commit the three audit documents as the first logical commit on that branch.
3. Begin Stage 1 (`docs/data_quality_report.md`) — fully self-contained, no external
   dependency, no blocked decision.
4. Open a decision report for CIBERSORTx (`docs/decision_reports/
   cibersortx_access.md`) so Stage 4 is not silently stalled later.
5. Clone (read-only inspection, not yet wired into the pipeline) the Hobotnica repo
   to unblock Stage 5 planning in parallel with Stage 1-2 engineering work.

## Explicit non-goals for now

- Not attempting CIBERSORTx without user-provided credentials.
- Not pushing anything to GitHub.
- Not claiming OSF pre-registration.
- Not writing the revised manuscript text before the underlying numbers exist.
- Not deleting or overwriting `Manuscript.docx`, `Manuscript-FINAL (2).docx`,
  `RESULTS_SUMMARY.md`, or anything under the original `data/` tree.
