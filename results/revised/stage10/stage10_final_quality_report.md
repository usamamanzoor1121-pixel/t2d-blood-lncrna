# Stage 10 final quality report

Branch `scientific-revision-medvedeva`. Written after the deliverables were
generated and the regression suites run, so every statement below reports a
result rather than an intention.

---

## 1. Deliverables

| # | File | Status |
|---|---|---|
| 1 | `manuscript_revised.docx` (+ `docs/manuscript_revised.md`) | present, 39,315 characters, 30 headings |
| 2 | `response_to_reviewer.docx` (+ `docs/stage10_response_to_reviewer.md`) | present, 34,070 characters, all 15 critiques quoted |
| 3 | `supplementary_tables.xlsx` | present, 16 data sheets + README |
| 4 | `stage10_claim_audit.tsv` | 42 claims |
| 5 | `stage10_figure_table_audit.tsv` | 47 assets, all present and hashed |
| 6 | `stage10_reference_audit.tsv` | 32 references |
| 7 | `stage10_reviewer_comment_mapping.tsv` | 15 critiques |
| 8 | `stage10_change_log.md` | present |
| 9 | `stage10_final_quality_report.md` | this file |
| — | `table_01_cohorts.csv`, `reference_list.md`, `baseline_manuscript_text.md`, `reference_cache/` | supporting outputs |

Scripts: `extract_manuscript.py`, `build_claim_audit.py`,
`build_stage10_audits.py`, `build_stage10_documents.py`,
`validate_manuscript_numbers.py`. Tests: `tests/test_stage10.py`.

---

## 2. Validation results

### 2.1 Numerical validation

`scripts/manuscript/validate_manuscript_numbers.py`: **33 of 33** machine-
checkable numerical claims re-derived from committed outputs and found in the
manuscript text. Exit code 0.

The gate was not decorative. On its first run it failed seven checks, every one
of them a real error in the first draft of the revised manuscript. All seven are
listed in `stage10_change_log.md` §3; the two that mattered most:

- **"removing the largest cohort (GSE221521)"** — GSE221521 is not the largest
  cohort. GSE181143 has 130 samples to its 124. GSE221521 has the largest *case
  group* (74 T2D) and is the most influential cohort under leave-one-out, named
  as most influential for 87 of the significant rows. This also corrected a
  carried-forward parenthetical in `docs/stage7_validation_report.md` §4.2,
  recorded as **deviation B35**.
- **"99 protein-coding and 7 lncRNA significant genes"** — correct, but only as
  *distinct genes in the unadjusted model*. The underlying files hold 186 and 14
  significant rows; the unadjusted subset holds 148 and 10 rows spanning 99 and
  7 distinct genes. The qualifier is now stated.

### 2.2 Regression suites

Run in the project's own environment (`venv/bin/python` under WSL, scipy 1.15.3,
pandas 2.3.3, numpy 2.2.6).

| Suite | Assertions | Failures | Skipped |
|---|---|---|---|
| `tests/test_stage6_meta.py` | 59 | 0 | 0 |
| `tests/test_stage7.py` | 45 | 0 | 0 |
| `tests/test_stage8.py` | 86 | 0 | 0 |
| `tests/test_stage9.py` | 82 | 0 | 0 |
| `tests/test_stage10.py` | 146 | 0 | 0 |
| `tests/syntax_check.R` | static, both passes clean | 0 | 0 |
| `tests/test_hobotnica_pipeline.R` | all pass | 0 | 0 |
| `tests/test_hobotnica_reference.R` | all pass | 0 | 0 |
| `tests/test_welch_equivalence.R` | all cohorts pass, max abs difference 5.3×10⁻¹⁵ | 0 | 0 |

The Stage 6 counts confirm the `.csv.gz` correction (deviation B26) is still
active: three assertions that had silently never run now run.

### 2.3 Stage 10 suite

`tests/test_stage10.py`: **146 assertions, 0 failures**, in thirteen groups:

1. the submitted DOCX on disk is byte-identical to its committed version, and
   the revised manuscript is a distinct file;
2. 7 whole-blood cohorts / 456 samples / 239 T2D / 217 control, and that the
   largest cohort and the largest case group are **different cohorts**;
3. 82 rows versus 60 distinct genes, 0 highly stable in any track, exactly one
   moderately stable lncRNA (BAIAP2-DT), 8 stable protein-coding genes after
   adjustment and no stable lncRNA;
4. all four criterion variants return 0 significant genes over 15,096;
5. 0 motifs significant against real promoters, 44 against the
   Poisson-binomial shuffle null, and that the superseded empirical-permutation
   flag remains all-False (deviation B32);
6. no prohibited claim is **asserted** anywhere, and six required disclosures
   are present;
7. all twelve deliverables exist;
8. the reviewer mapping covers critiques 1–15 with no gaps, and critiques 3, 4
   and 12 are the partially addressed ones;
9. every contradicted claim carries an action other than "retain";
10. every cited figure and table exists and still matches its recorded md5;
11. every reference the revision adds is verified against a committed Europe PMC
    cache record and carries both a DOI and a PMID;
12. both DOCX files open, contain no leaked markdown, and the response holds
    exactly 15 quoted reviewer comments; the workbook's README documents every
    sheet;
13. every in-text citation resolves to a numbered reference (31 of 32 are
    actually cited), and author contributions are left for the authors.

Group 6 required rework. A blanket substring ban failed on correct text,
because the manuscript legitimately contains "do not establish a robust,
independently replicated lncRNA biomarker signature" and the response quotes
both the reviewer and the two earlier drafts verbatim. The check now classifies
each occurrence as negated, quoted, or inside a reference entry, and fails only
on an assertion. That is the harder check to write and the only one worth
having.

A second bug surfaced while writing that check and is worth recording, because
it would have made the check silently useless: the negation regex's word
boundaries had been written as literal backspace bytes rather than as a regex
word-boundary escape, so `_NEG.search` matched nothing and every occurrence
was classified as asserted.
The check was failing loudly, which is how it was found; a check written the
other way round - banning the phrase only when a marker is *present* - would
have passed while testing nothing.

### 2.4 Document integrity

Both DOCX files were opened and read back after generation: ZIP containers
intact, `word/document.xml` present, titles set, no markdown syntax surviving
into the rendered text. The workbook was reopened and every sheet confirmed
against its README row.

---

## 3. Independent final read, four perspectives

### 3.1 A statistical reviewer

Would ask whether the two synthesis criteria are being mixed. They are not:
§2.4 states they are reported side by side and never combined, §3.2 reports the
published criterion's null and §3.3 the fixed-effect result, with the stability
analysis immediately following. The row-versus-gene distinction is now explicit
in three places. The chance-level Hobotnica H-score of ~0.501 is stated where
the H-scores appear, not buried. The power analysis is described as approximate.
**Remaining exposure:** the simulation in §3.8 is parameterised from the
observed data, so its false-discovery figures characterise this design rather
than establishing general operating characteristics. This is stated.

### 3.2 A diabetes biologist

Would ask what, if anything, is biologically real here. The honest answer the
manuscript gives: one coherent theme (neutrophil granule content), which is not
independent of the positive control that supplies its external support, is
driven by 9 of 60 genes, loses all but one term when two shared genes are
removed, and is exactly what differing neutrophil fractions would produce. The
manuscript calls it a hypothesis worth a designed test, not a finding.
**Remaining exposure:** a reader who wants a biological conclusion will not find
one. That is the result, not an omission.

### 3.3 A reproducibility or methods reviewer

Would ask whether the claims can be checked. Every numerical claim is traceable
to a committed output and machine-verified; every figure and table is hashed;
every added reference is backed by a cached retrieval record with an access
date; promoter sequences are committed so the motif step reproduces offline;
determinism of the randomised components was verified by re-running under
differing `PYTHONHASHSEED`, not assumed. Deviations B26 and B30–B35 are
recorded, including the ones that were our own errors.
**Remaining exposure:** six of the nine original promoter sequences were
re-fetched and the serving Ensembl release is unrecoverable, so Track A
reproduces the code and the published values, not the exact original bytes.
Dependencies were rebuilt after the venv deletion recorded in
`PROJECT_CLEANUP/`, so the environment is pinned but not the original one.

### 3.4 The original reviewer

Would ask whether their fifteen points were answered or deflected. Twelve are
fully addressed. Three are partially addressed and labelled as such — cell
composition (measured, not resolved), covariate handling (documented; the
absent metadata cannot be modelled) and the positive control (demonstrated for
the coding case, with one documented failure and **no lncRNA control available
at all**). Their point 7 was resolved against the original interpretation
rather than in its favour: the motif argument is withdrawn. Their point 15 was
accepted in full, including restoring a hedge the submitted draft had inverted.
**Remaining exposure:** critique 3 is the study's dominant unresolved
confounder, and no amount of reanalysis of these datasets will resolve it.

---

## 4. Constraints observed

| Constraint | Status |
|---|---|
| No push to any remote | **no remote is configured**; nothing has been pushed |
| Work only on `scientific-revision-medvedeva` | confirmed; HEAD is on that branch |
| Preserve all commits; do not rewrite history | no rebase, reset, amend of a pushed commit, or force operation |
| Do not overwrite the submitted manuscript | asserted byte-identical to HEAD by `tests/test_stage10.py` §1 |
| Do not delete or overwrite Stage 0–9 outputs | no result file altered; the single documentation correction is recorded as B35 |
| Do not modify `PROJECT_CLEANUP/` | untouched, still untracked |
| Keep the tree clean apart from that directory | confirmed after each commit |
| Do not stage unrelated files | commits are scoped; see §5 |
| No large downloaded resources committed | the only new retrievals are 23 Europe PMC JSON records, ~0.5 MB total, each a provenance record for a citation |
| No change to authorship or affiliations | unchanged; author contributions deliberately left blank |
| No invented experiments, citations or counts | every added citation verified against a cached record; two typed citation errors caught this way |

---

## 5. Commits

| Commit | Content |
|---|---|
| `26d4b2c` | Stage 10 design and pre-edit audit, before any manuscript editing |
| `5f7c709` | claim-by-claim audit of the baseline manuscript |
| `7cdb091` | revised manuscript working copy |
| `3011320` | reviewer response, audit tables and verified reference list |
| *(this pass)* | generated documents, validation gate, Stage 10 tests, change log, this report, deviation B35 |

---

## 6. Readiness assessment

**Ready for author review. Not ready for submission without author input.**

What is finished: the scientific content, the response to all fifteen
critiques, the supplementary tables, the figure and reference audits, the
validation gate and the test suite. The manuscript's claims are consistent with
the committed evidence, and the places where the evidence is weak say so.

What the authors must supply before submission:

1. **"BIRTHS"** — an undefined acronym in the baseline. It appears in both
   drafts, so it is the authors' own; flagged, not guessed.
2. **Author contributions** — not drafted.
3. **The AI-use disclosure** — drafted, needs confirmation and journal-specific
   wording.
4. **Figure placement** — which of the 31 committed figures are main-text is a
   proposal in the audit, not a decision.
5. **Claim C25** — "a class of molecules that has never been tested in such
   numbers or in the same way in this tissue" could not be resolved from the
   committed evidence either way.
6. **Reference style and section order** — numbering is internally consistent
   but not formatted to any specific journal.
7. **A decision on target journal**, which will determine abstract length,
   reference style and whether the supplementary workbook needs splitting.

One judgement to record plainly, because it is the authors' to make and not
ours: **this revision reports a null result with quantified sensitivities, not a
biomarker discovery.** The original framing cannot be restored without
contradicting the committed evidence. If a positive framing is wanted, new data
is required — larger cohorts, measured cell composition, and validation
independent of selection — not a different analysis of these eight series.
