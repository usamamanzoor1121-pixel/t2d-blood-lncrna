# Code-release readiness

Assessed as a potential public software release, per Part XI. The underlying
findings were established in
`../submission_readiness/code_release_readiness.md`; this re-states them against
the fourteen dimensions Part XI asks for, and adds what the documentation
reconstruction changed.

**Verdict: NOT ready for public release.** Two FAILs, both the same root cause —
the revision code is unpublished — plus one licensing item that needs an author
decision. Everything else now passes or is documented.

## Matrix

| # | Requirement | Evidence | Status | Blocker? |
|---|---|---|---|---|
| 1 | Completeness of the final workflow | all 95 `scripts/` files present and organised by analysis step; 718 output files committed; the 17 gate inputs all tracked | **PASS** | no |
| 2 | Source-code availability | **113 of 124 code files are not in the public repository.** The public repo holds the 7 numbered first-pass scripts plus `main.nf`/config | **FAIL** | **yes** |
| 3 | Dependencies | `requirements.txt` covers the first-pass pipeline only; the R stack is undocumented; **Hobotnica has no recorded commit or tag**; pinned `numpy==2.2.6` fails to install on Python ≥3.13 | **PARTIAL** | **yes** for NARGAB |
| 4 | Documentation | 19 public documents created or rewritten this stage: README, 11 `docs/` narrative files, 4 area READMEs, `CITATION.cff`, `CONTRIBUTING.md`. Every link resolves (48 checked) | **PASS** — new this stage | no |
| 5 | Data provenance | all eight accessions tabulated in the authoritative `table_01_cohorts.csv`, which the gate reads; per-cohort caveats documented | **PASS** | no |
| 6 | Data access | public GEO, not redistributed; processed matrices included; large reference files fetched. Stated in `docs/data_availability.md` | **PASS** | no |
| 7 | Licence | MIT applied and unchanged. **Not reviewed** against third-party code (Hobotnica, xCell, xCell2), data licensing, or three institutions' requirements | **NOT VERIFIED** | **yes**, pending author input |
| 8 | Third-party software | `.hobotnica_src/` git-ignored and not redistributed; xCell/xCell2 not vendored; all third-party packages are dependencies, not copies | **PASS** | no |
| 9 | Sensitive information | zero credentials, tokens or keys across all scanned files; no `C:\Users\...` path; 11 already-public author e-mails in cached JSON, recommended for stripping | **PASS** | no |
| 10 | Clean-environment execution | pinned environment **fails** to install on a current Python; full pipeline run never attempted; the documented WSL reference environment was unavailable | **FAIL** | **yes** for NARGAB |
| 11 | Tests | 1,162 Python checks pass, 0 fail; 4 R suites exit 0; `tests/README.md` now explains what passing does and does not mean | **PASS** | no |
| 12 | Output reproduction | **89 of 89** manuscript claims re-derived from committed outputs in a clean isolated venv with libraries newer than the pins. Levels 2, 3 and 5 **NOT VERIFIED** | **PARTIAL** | no |
| 13 | Manuscript consistency | 17 of 17 claims agree across the public docs, the canonical manuscript and all three variants; zero inconsistencies | **PASS** — verified this stage | no |
| 14 | Citation metadata | `CITATION.cff` created, valid CFF 1.2.0, **no DOI, version or release date asserted** because none exists; the open authorship decision is recorded in the file | **PASS** | no |

## Blockers, in dependency order

1. **Publish the revision code** (#2). An author decision. 113 files; every main
   figure and table in the manuscript is produced by code that is not public.
2. **Document the R environment** (#3). No `renv.lock`, no R version, and
   Hobotnica's commit is unrecorded — a dependency of the reported H-score results
   that an independent researcher cannot currently obtain.
3. **State the Python prerequisite** (#3, #10). The pins are 3.10.12-specific and
   fail hard on ≥3.13; `docs/software_environment.md` now says so prominently, but
   the repository still offers no installable manifest for a current interpreter.
4. **Review the licence** (#7). MIT is applied; whether it is correct given
   third-party dependencies and institutional requirements is unreviewed.

Drafted artefacts for 2–3 are staged, unpublished, at
`../submission_readiness/release_candidate/`:
`PRE_RELEASE_CHECKLIST.md`, `requirements-revision.txt`, `R_DEPENDENCIES.md`,
`PROPOSED_RELEASE_README.md`, `path_hardcode_fix.md`.

## What this stage improved

Dimensions 4, 13 and 14 moved from absent or unverified to PASS:

- **#4 Documentation** — the repository previously documented the first-pass
  analysis and, in two places, contradicted the completed findings. It now
  documents the completed study, and `docs/reproducibility.md` states the release
  and environment gaps rather than leaving a reader to discover them.
- **#13 Manuscript consistency** — verified explicitly for the first time, across
  all five documents.
- **#14 Citation metadata** — `CITATION.cff` did not exist. It now does, with no
  invented DOI.

## What this stage deliberately did not do

- **No code was published, pushed, tagged or released.** No remote exists on this
  repository and none was created. A GitHub token supplied in the task prompt was
  not used.
- **No GitHub release was created**, and no badge implying publication, testing,
  DOI registration or release status was added.
- **No DOI was created or claimed.**
- **No licence was changed.**
- **Visibility was not altered** — there is nothing here that could alter it.

## A distinction worth keeping

**A repository being visible on GitHub does not mean the final revised workflow is
publicly available.** That is precisely the situation here: the public repository
is visible and contains real, working code — the first-pass pipeline — while the
code that produces the manuscript's reported results is not there. The public
README now states this, so a visitor is not misled by the repository's existence.
