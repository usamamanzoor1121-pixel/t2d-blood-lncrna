# R dependencies

The R side of the analysis has **no `renv.lock`, no `sessionInfo()` capture and
no R version statement**. This list was extracted from the `library()` /
`require()` / `requireNamespace()` calls in the 14 R scripts under `scripts/`.

The version column is left blank wherever no version was captured. Stating
one that was never recorded would be worse than leaving it blank. Hobotnica is
the exception: it declares no release version but is pinned by commit, with
checksums, as described below.

| Package | Source | Load sites | Version used | What depends on it |
|---|---|---:|---|---|
| **Hobotnica** | **third-party, GitHub** | 9 | **pinned by commit** `6e2941ec` | signature-quality H-scores, nested CV, cross-cohort transfer (Table 5, §3.6) |
| xCell | third-party, GitHub | 7 | not recorded | cell-composition deconvolution — returns enrichment scores, not measured cell fractions (§3.4) |
| xCell2 | third-party, GitHub | 1 | not recorded | deconvolution cross-check |
| edgeR | Bioconductor | 5 | not recorded | per-cohort differential expression |
| limma | Bioconductor | 3 | not recorded | per-cohort differential expression |
| DESeq2 | Bioconductor | 2 | not recorded | per-cohort differential expression |
| GSVA | Bioconductor | 2 | not recorded | signature scoring |
| sva | Bioconductor | 1 | not recorded | ComBat-seq batch-correction comparison |
| rsvd | CRAN | 2 | not recorded | randomised SVD |
| parallel, methods, stats | base R | 13 | ships with R | — |

Loading sites: `scripts/deconvolution/run_xcell.R`,
`scripts/differential_expression/run_de_methods.R`,
`scripts/hobotnica/{covariate_controls,cross_cohort_transfer,hobotnica_core,nested_cv,null_baseline,run_hobotnica,selection_aware_null}.R`,
`scripts/lib/cohort_io.R`, and the four R suites under `tests/`.

## How Hobotnica is pinned

Hobotnica declares no release version, so it is pinned by **commit** instead.
`scripts/setup/install_hobotnica.sh` fetches
`https://github.com/lab-medvedeva/Hobotnica-main` at commit
`6e2941ec7225a390c3985c40b7a3fb5b47279f18` and verifies two sha256 checksums
before installing:

| File | sha256 |
|---|---|
| `R/Hobotnica.R` | `178e781bdb25579defe9aa528917936009ca36f712d7688a916457ec59a749ac` |
| `R/utils.R` | `c1f1e9a4bff02791eb04d148d85aac3844a4632fdb586447a1e8e9e1beb772ac` |

The clone lives in `.hobotnica_src/`, which is gitignored deliberately: the
package's upstream `DESCRIPTION` declares MIT while its `LICENSE` file is
GPL-2, and that inconsistency is not this project's to resolve by
redistributing the code. Pinning the commit plus the two checksums is the
provenance; vendoring would not be.

Installed and verified in this environment as **Hobotnica 0.1.0**, from that
commit, with both checksums matching.

## The one remaining blocker

**No R version, no `renv.lock`, no `sessionInfo()` is recorded anywhere.**
Bioconductor packages are pinned to a Bioconductor release, which is itself
pinned to an R minor version, so "edgeR" without a version is not
reproducible. *What would close it:* capture `sessionInfo()` from the
environment that produced the committed outputs and commit it, or add an
`renv.lock`.

Until that is closed, the Bioconductor-dependent results — the per-cohort
differential expression and the cell-composition deconvolution — can be re-run
only against whatever package versions a reader happens to install. The
Python-only verification path
(`scripts/manuscript/validate_manuscript_numbers.py`) is unaffected and has
been run in a clean environment; see [`reproducibility.md`](reproducibility.md)
for which of the five levels of reproducibility this repository actually
reaches.

## Platform note

`tests/test_hobotnica_pipeline.R` asserts that the signature scores do not
depend on `n_cores`, and to do that it runs the scorer with four cores. The
parallel path uses `parallel::mclapply`, which needs a Unix fork, so **this
suite cannot run on Windows** and halts before its first assertion. It needs a
Linux or macOS host. `tests/test_hobotnica_reference.R` has no such dependency
and passes.

Licensing note: Hobotnica's upstream `DESCRIPTION` declares MIT while its
`LICENSE` file is GPL-2. That inconsistency is not this project's to resolve by
redistributing the code, which is why the source is fetched at install time
rather than vendored. See [`data_availability.md`](data_availability.md).
