# Software environment

This page records what the analysis actually needs, including the parts that are
**not yet adequately documented**. Those gaps are listed rather than smoothed over,
because they currently limit independent re-execution.

## Python

**Version used to generate the committed results: 3.10.12.**

> **This matters.** `requirements.txt` pins `numpy==2.2.6`, which has **no wheel
> for Python ≥3.13** and fails to build from source. `pip install -r
> requirements.txt` on a current Python errors with `metadata-generation-failed`.
> Use a 3.10 interpreter for the pinned environment.

`requirements.txt` pins 21 packages, but its own header states they are the
dependencies "imported by 00-05_*.py" — that is, **the `00-05_*.py` pipeline only**. The
direct dependencies there are pandas 2.3.3, numpy 2.2.6, scipy 1.15.3,
statsmodels 0.15.0, matplotlib 3.10.9, requests 2.34.2.

### Not covered by `requirements.txt`

The Python steps under `scripts/` additionally import:

| Package | Used for |
|---|---|
| `python-docx` (imported as `docx`) | manuscript document generation |
| `xlsxwriter` | supplementary workbook (pandas `ExcelWriter` engine) |
| `pypdf` | rendered-PDF quality checks |

A draft manifest covering these is at
`results/revised/submission_readiness/release_candidate/requirements-revision.txt`.
It is a draft: versions still need pinning from the real environment.

### Verification works on newer libraries

The numerical gate was confirmed to pass in a clean virtual environment on
**pandas 3.1.1, numpy 2.5.5, scipy 1.18.1** — all newer than the pins. So
re-verifying the manuscript's numbers does **not** require reconstructing the
original environment; re-running the analysis does.

## R

**No R version is recorded anywhere in this repository.** There is no `renv.lock`
and no `sessionInfo()` capture. This is a genuine gap: Bioconductor packages are
pinned to a Bioconductor release, which is itself pinned to an R minor version, so
a package name without a version is not reproducible.

Packages loaded by the 14 R scripts, extracted from source:

| Package | Source | Used for |
|---|---|---|
| **Hobotnica** | third-party, GitHub | signature-quality H-scores, nested CV, cross-cohort transfer |
| xCell | third-party, GitHub | cell-composition deconvolution; returns enrichment scores, not measured cell fractions |
| xCell2 | third-party, GitHub | deconvolution cross-check |
| edgeR | Bioconductor | per-cohort differential expression |
| limma | Bioconductor | per-cohort differential expression |
| DESeq2 | Bioconductor | per-cohort differential expression |
| GSVA | Bioconductor | signature scoring |
| sva | Bioconductor | ComBat-seq batch-correction comparison |
| rsvd | CRAN | randomised SVD |
| parallel, methods, stats | base R | — |

> **Hobotnica has no recorded provenance.** Its source sits in `.hobotnica_src/`,
> which is git-ignored, so it is neither committed nor described. The upstream
> repository, commit and release tag are recorded nowhere, and the
> signature-quality results depend on it. An independent researcher cannot
> currently obtain the same version.

Full extraction:
[`R_DEPENDENCIES.md`](R_DEPENDENCIES.md).

## External tools

| Tool | Requirement | Used for |
|---|---|---|
| Nextflow | current release | orchestrates the `main.nf` pipeline |
| JDK | **≥17** | required by Nextflow |

`install_nextflow.sh`, `run_nextflow.sh` and `setup_env.sh` are provided for the
original pipeline. They contain WSL-style absolute paths
(`/mnt/d/T2D_lncRNA_Standalone`) and will need adjusting for other checkouts.

## Operating-system assumptions

The committed results were produced on **Windows 11 with WSL2 (Ubuntu)**: the
Python and R analysis ran inside WSL, and document generation ran on the Windows
interpreter.

Nothing in the analysis is Windows-specific, but two practical notes:

- The shell helper scripts assume a WSL layout and hard-code a drive path.
- `wsl.exe` mangles literal backslashes when reconstructing argv, which affected
  tool invocation during development; the code works around it with POSIX string
  handling. If you port the R/Hobotnica steps to native Linux this is irrelevant.

## Random seeds

All result-affecting randomness is explicitly seeded — see
[`reproducibility.md`](reproducibility.md#determinism) for the per-component table.
Defaults are CLI-overridable (`--seed`, default `20261111`).

## Known gaps, consolidated

| Gap | Consequence | Where tracked |
|---|---|---|
| pins are Python-3.10-specific and fail on ≥3.13 | the pinned environment cannot be built on a current interpreter | this page; `reproducibility.md` |
| `requirements.txt` covers only the `00-05_*.py` pipeline | the Python dependencies of the `scripts/` steps are undocumented in the repo root | draft manifest staged |
| no R version, no `renv.lock`, no `sessionInfo()` | the R environment is not reconstructible | `R_DEPENDENCIES.md` |
| no R version, no Bioconductor release recorded | the Bioconductor side of the environment is not reconstructible | `R_DEPENDENCIES.md` |
| shell scripts hard-code `/mnt/d/...` | scripts need editing for any other checkout | this page |

These are recorded as outstanding work, not as reasons the results are unreliable:
the reported numbers are independently re-derivable from the committed outputs
without any of the above (see [`reproducibility.md`](reproducibility.md), level 4).
