# Repository reconstruction report

What changed in the public-facing presentation, why, and what remains open.

**Branch** `scientific-revision-medvedeva` · **base commit** `2e4a446` ·
**no git remote configured** · nothing pushed, published or distributed.

---

## 1. The problem this fixed

The repository's public documentation described the **first-pass analysis**, not
the completed study. Three specific consequences:

**The headline figures were the superseded scope.** The README reported "466 real
samples (244 T2D, 222 Control) pooled across 8 independent public GEO cohorts".
Those arithmetic totals are correct for all eight series, but the completed study's
primary analysis is the **seven whole-blood cohorts, 456 samples (239 T2D, 217
control)**, with the PBMC series held out and never pooled. The public front page
therefore advertised a pooling the study deliberately does not do.

**It presented interpretations the completed analysis contradicts.** The README
stated that the promoter motif scan "flags NR1H4 (FXR) motifs independently at two
top candidates — a coherent, biologically plausible pattern worth mechanistic
follow-up". The completed analysis found **no motif enriched against real
promoters**, and that **NR1H4 is effectively absent from whole blood** (0.00 TPM,
last of 54 GTEx tissues). It also listed EPHA2, ZBED3, TPCN1, GABPB1-AS1,
SIGLEC17P and LINC02044 as candidates with "strong nominal significance"; in the
completed analysis those are **not significant**, and LINC02044 is **not evaluable
at all** (measured in 0 of 7 cohorts).

**`docs/` told the story of the revision.** Of 32 tracked files there, **27 were
internal** — per-stage reports, design documents, trackers, audits, decision
records and the pre-submission review itself. A visitor had to reconstruct the
study from development history.

## 2. What was done

### Rewritten

| File | Change |
|---|---|
| `README.md` | rewritten as the scientific entry point: question, findings with qualifications, design, workflow, navigation, verification, availability, honest scope. Original preserved at `preserved_originals/README.md.original` |

### Created — public scientific documentation

`docs/README.md` (index that separates science from internal records), plus
`study_overview.md`, `research_questions.md`, `study_design.md`,
`cohorts_and_samples.md`, `analytical_workflow.md`, `statistical_methods.md`,
`results_summary.md`, `interpretation_and_limitations.md`, `reproducibility.md`,
`data_availability.md`, `software_environment.md`.

Navigation and status for each area: `scripts/README.md`, `results/README.md`,
`data/README.md`, `tests/README.md`.

Repository metadata: `CITATION.cff`, `CONTRIBUTING.md`.

**19 public documents**, hashed in `public_documentation_manifest.json`.

### Not done, deliberately

**No file was moved and no directory was renamed.** The verification gates read
specific paths under `results/`, and
`scripts/manuscript/validate_manuscript_numbers.py` reads the pre-specified
stability thresholds from `docs/stage7_design.md` **at run time**. Reorganising for
tidiness would break verification for no scientific gain. Where a directory name is
historical but its contents are current (`scripts/stage7/`, `results/revised/stage7-9/`),
the status is **documented** rather than renamed.

**No historical file was deleted.** `RESULTS_SUMMARY.md`, the seven numbered
first-pass scripts, `main.nf`, and `data/tables/` + `data/figures/` all remain and
are still executable or readable. Each is now labelled for what it is.

**No internal record was removed.** All 445 internal files stay in place. They are
the audit trail, several are cited by the gates, and `docs/stage7_design.md` is a
run-time input.

## 3. How the narrative was reconstructed

The authoritative sources were established first, and every number the task brief
supplied was **verified against the committed outputs** before being used. All
checked out exactly:

| Claim | Verified against | Result |
|---|---|---|
| 7 cohorts, 456 samples, 239/217 | `stage10/table_01_cohorts.csv` | exact |
| 0 highly stable; 60 protein-coding + BAIAP2-DT | `stage7/stability_classification.csv.gz` | exact (82 gene–method rows over 60 distinct genes) |
| FDR 0.58 / 0.41 / 0.14, CI 0.011–0.579 | `stage7/simulation_performance.csv` | exact: 0.5791, 0.4137, 0.1420, CI 0.0109–0.5790 |
| 984 lncRNA at k≥3, 94 at k=7, 13,220 protein-coding | `meta_analysis/gene_cohort_coverage.csv.gz` | exact |
| 75.7% below six-cohort coverage | same | exact: 745/984 |
| 624 transfer observations | `hobotnica/cross_cohort_transfer.csv` | exact **for its stated filter** — see below |
| 8 adjusted-model stable protein-coding genes | `stage7/stability_classification.csv.gz` | exact (plus 12 outside both tracks) |

**One figure needed investigation.** The transfer file holds **1,312** rows, not
624. The 624 is the subset the manuscript reports: `same_cohort == false`,
`target_tissue == whole_blood`, source cohort also whole blood, `model == unadj` —
42 ordered pairs at ~14.9 rows per pair. The public documentation now **states that
filter** rather than implying the file has 624 rows.

The narrative itself follows the manuscript's own order and wording, so the
repository and the manuscripts use the same terminology throughout.

## 4. Historical material excluded from the public narrative — and kept

Classified by the Part X categories; full per-file detail in `file_manifest.csv`.

| Category | Files | Disposition |
|---|---:|---|
| 1 — final scientific workflow | 95 | retained; documented in `scripts/README.md` |
| 1 — public scientific documentation | 6 + 13 new | the new narrative |
| 2 — final scientific output | 718 | retained; documented in `results/README.md` |
| 3 — supporting reproducibility | 44 | retained |
| 4 — historical first-pass pipeline | 23 | **retained and labelled**, not deleted |
| 5 — internal manuscript record | 445 | **retained in place**, labelled internal |
| 8 — unclassified | **0** | — |

Excluded from the public narrative but preserved: all `docs/stage*` reports and
designs, `docs/decision_reports/`, `docs/review/`,
`docs/stage10_response_to_reviewer.md`, `docs/stage_tracker.md`,
`docs/implementation_roadmap.md`, `docs/revision_protocol.md`,
`docs/technical_audit.md`, `docs/editorial_issues.md`,
`docs/scientific_gap_analysis.md`, and the `results/revised/stage11–15`,
`manuscript_reconstruction`, `submission_readiness` and `github_reconstruction`
directories.

**No git history was rewritten. No commit, tag or branch was removed.**

## 5. Validation

32 of 32 reconstruction checks pass (`reconstruction_validation.json`):

- **every relative link resolves** (48 checked) and every backtick-quoted repo path
  exists (64 checked);
- **18 required scientific values are present** in the public docs;
- **9 forbidden claim patterns are absent** — λ proving FDR control, nominal 5% FDR
  control, 624 independent observations, measured cell fractions, replication for
  moderate stability, motifs establishing mechanism, marketing language,
  preregistration, and any invented DOI;
- **no stage narrative** in the six core scientific documents;
- no credential or token in any of 178 Markdown/CFF files.

Unchanged after the rewrite: numerical gate **89/89**, consistency **22/22**,
rendered-document QC **41/41**, test suites **1,162 passed / 0 failed**. The
originally submitted manuscript is unchanged at `7b3960ac…`.

**Four checker false positives were found and corrected rather than acted on**, and
are recorded because each would otherwise read as a documentation defect: a
contrast table whose left column deliberately prints each overclaim in order to
deny it; denials where the negator *follows* the phrase ("treating them as 624
independent observations **would be invalid**"); two git-ignored files named
precisely to say they are not committed; and `"90 of 90"`, an Abstract-only
phrasing, where §3.10 — carried verbatim into all three manuscript variants —
says "all 90 published rows". The underlying evidence file has exactly 90 rows.

## 6. What remains open

**Not resolved here, and not resolvable by inference:**

| Item | Status |
|---|---|
| **Code release** | 113 of 124 code files are still unpublished. The public repository contains the first-pass pipeline only. This is an author decision |
| **R environment** | no `renv.lock`, no R version, and **Hobotnica's commit/tag is unrecorded** — documented in `docs/software_environment.md` as a real blocker |
| **Pinned Python environment** | `numpy==2.2.6` has no wheel for Python ≥3.13 and fails to build; the pins are 3.10.12-specific |
| **Licence review** | MIT is already applied and unchanged. Whether it is correct given third-party code (Hobotnica, xCell) and institutional requirements was **not** reviewed — author decision |
| **CITATION.cff author list** | reproduces the manuscript's authors of record. One further contributor is credited in the contributions statement but is not an author of record; that is an open author decision (AD-02) and the file says so |
| **No DOI** | none registered; none invented. `CITATION.cff` records the absence explicitly |
| **Clean-environment full pipeline run** | not verified; blockers listed in `docs/reproducibility.md` |

## 7. Honest status

| Condition | State |
|---|---|
| scientifically documented | **yes** |
| scientifically verified | **yes** — 89/89 from committed outputs, in a clean environment |
| computationally reproducible | **partial** — level 4 of 5; levels 2, 3 and 5 unverified |
| editorially organised | **yes** |
| licensing cleared | **no** — MIT applied but not reviewed against third-party code |
| technically ready for public release | **no** — the revision code is not released |
| author approved | **no** |
| actually published | **no** |
