# Reproducibility audit

Re-checked after the documentation rewrite. The substantive environment findings
are unchanged from
`results/revised/submission_readiness/code_release_readiness.md`; this records what
this stage verified and added.

## Environment

| | |
|---|---|
| Python used for the committed results | **3.10.12** (per the `requirements.txt` header) |
| Python used for this audit | 3.14.7 (Windows), plus an isolated venv |
| R | **version not recorded anywhere in the repository** |
| External tools | Nextflow + JDK ≥17 for the first-pass pipeline |
| OS of record | Windows 11 + WSL2 (Ubuntu) |

**WSL — the documented reference environment — was unavailable during the
preceding audit** (`Wsl/Service/CreateInstance/HCS_E_CONNECTION_TIMEOUT`) and was
not re-attempted here. The R steps therefore remain unexecuted.

## Dependencies

`requirements.txt` pins 21 packages, but its own header scopes them to the
dependencies "imported by 00-05_*.py" — the **first-pass pipeline only**.

Not covered by it: `python-docx`, `xlsxwriter`, `pypdf`, and the entire R stack
(Bioconductor edgeR / limma / DESeq2 / GSVA / sva, CRAN rsvd, third-party xCell and
xCell2, and **Hobotnica, whose commit or tag is recorded nowhere**).

All of this is now stated in the public documentation rather than left for a reader
to discover: `docs/software_environment.md` carries a consolidated "Known gaps"
table, and `docs/reproducibility.md` lists the blockers as blockers.

## Execution and tests, re-run after the rewrite

| Check | Result |
|---|---|
| numerical gate | **89 of 89** claims traced |
| consistency gate | **22 of 22** checks |
| rendered-document QC | **41 of 41** checks |
| Python suites (11) | **1,162 passed, 0 failed** |
| reconstruction validation | **32 of 32** checks |
| R suites (4) | **not run in this stage**; last recorded run exit 0 |

The rewrite introduced no regression.

## Clean-environment reproduction

Established in the preceding audit and unchanged: a fresh virtual environment with
**pandas 3.1.1, numpy 2.5.5, scipy 1.18.1** — all *newer* than the pinned versions
— re-derives **89 of 89** claims for the canonical manuscript and for all three
journal variants.

The pinned environment itself **cannot be built on a current Python**:
`numpy==2.2.6` has no wheel for ≥3.13 and its source build fails with
`metadata-generation-failed`.

## The five levels, kept apart

| Level | Status |
|---|---|
| 1. test suites pass | **VERIFIED** — 1,162 checks |
| 2. pipeline executes end to end | **NOT VERIFIED** |
| 3. intermediate outputs regenerate | **NOT VERIFIED** — the gate reads them, it does not rebuild them |
| 4. manuscript numbers reproduce from committed outputs | **VERIFIED** — clean environment, newer libraries |
| 5. independent clean-environment reproduction from raw data | **NOT VERIFIED** |

These are graded identically in the public `docs/reproducibility.md`, so a reader
is told exactly what this audit concluded rather than a rounded-up version of it.

## Limitations of this audit

- No pipeline stage was executed and no raw data were downloaded.
- The R environment was not instantiated, so no R-dependent output was
  regenerated.
- No figure image was opened; figure *files* are verified by hash and PNG validity
  elsewhere.
- `PROJECT_CLEANUP/` is untracked and was not inventoried.
