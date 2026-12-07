# R dependencies of the revision — extracted from source

**Nothing in the repository currently documents these.** There is no
`renv.lock`, no `sessionInfo()` capture and no R version statement anywhere.
This list was extracted by this audit from `library()` / `require()` /
`requireNamespace()` calls across the revision's 14 R scripts. The version
column is deliberately empty: no version is recorded anywhere in the
repository, and inventing one would be worse than leaving it blank.

| Package | Source | Load sites | Version used | What depends on it |
|---|---|---:|---|---|
| **Hobotnica** | **third-party, GitHub** | 9 | **not recorded** | signature-quality H-scores, nested CV, cross-cohort transfer (Table 5, §3.6) |
| xCell | third-party, GitHub | 7 | not recorded | cell-composition deconvolution (§3.4) |
| xCell2 | third-party, GitHub | 1 | not recorded | deconvolution cross-check |
| edgeR | Bioconductor | 5 | not recorded | per-cohort differential expression |
| limma | Bioconductor | 3 | not recorded | per-cohort differential expression |
| DESeq2 | Bioconductor | 2 | not recorded | per-cohort differential expression |
| GSVA | Bioconductor | 2 | not recorded | signature scoring |
| sva | Bioconductor | 1 | not recorded | ComBat-seq batch-correction comparison |
| rsvd | CRAN | 2 | not recorded | randomised SVD |
| parallel, methods, stats | base R | 13 | ships with R | — |

R scripts loading these: `scripts/deconvolution/run_xcell.R`,
`scripts/differential_expression/run_de_methods.R`,
`scripts/hobotnica/{covariate_controls,cross_cohort_transfer,hobotnica_core,nested_cv,null_baseline,run_hobotnica,selection_aware_null}.R`,
`scripts/lib/cohort_io.R`, and the four suites under `tests/`.

## The two blockers this list exposes

1. **Hobotnica has no recorded provenance.** Its source sits in
   `.hobotnica_src/`, which is **gitignored**, so it is neither committed nor
   described. The upstream repository, commit and release tag are recorded
   nowhere. A reader cannot obtain the same version, and the H-score results
   in Table 5 and §3.6 depend on it. *Action: record the upstream URL and the
   exact commit SHA or release tag, and state it in the Methods.*

2. **No R version is stated anywhere.** Bioconductor packages are pinned to a
   Bioconductor release, which is itself pinned to an R minor version, so
   "edgeR" without a version is not reproducible. *Action: capture
   `sessionInfo()` from the environment that produced the committed outputs
   and commit it, or add an `renv.lock`.*

Neither is difficult. Both are required before a NARGAB submission, because
that journal's open-source and reproducibility requirements are conditions of
publication rather than desiderata.
