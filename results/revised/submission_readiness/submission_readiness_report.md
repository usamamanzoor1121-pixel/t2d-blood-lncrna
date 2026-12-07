# Submission-readiness report

Audit of the three journal-specific manuscript versions for submission
readiness, reproducibility-package readiness and final manuscript quality.
**This was an audit and preparation stage. Nothing was submitted, published,
pushed or distributed, and no publisher was contacted.**

**210 consolidated checks: 168 PASS, 21 PARTIAL, 16 NOT VERIFIED, 5 FAIL.**
Machine-readable in `submission_readiness_checks.csv` / `.json`.

---

## 1. Headline

**None of the three versions is submission-ready, and the reasons are
specific and bounded.** The science is in good order; what is missing is
release of the code, two author decisions, a compliance relocation and a
build-tooling gap.

The six conditions the brief asks to be kept apart:

| Condition | Status | Basis |
|---|---|---|
| **Scientifically validated** | **YES** | 89/89 numerical claims re-derived from committed outputs in a clean isolated environment, for the canonical manuscript and all three variants. 63 of 64 scientific-guard checks pass |
| **Editorially proofread** | **NO** | Structural inspection passed 99 checks, but **no page was seen as an image**. 15 checks are NOT VERIFIED because no rasteriser exists here. A human must read the three PDFs |
| **Technically reproducible** | **PARTIAL** | Level 4 of 5 achieved (final numbers, clean environment). Levels 2, 3 and 5 are NOT VERIFIED; the pinned environment **fails to install** on a current Python |
| **Journal compliant** | **NO** | 1 FAIL and multiple PARTIALs per journal. The AI disclosure is in the wrong section for **all three**; figure format/resolution is unverified for all three; funding and competing interests are undrafted |
| **Author approved** | **NO** | 6 of 13 decisions open; AD-02 and AD-03 block all three journals |
| **Ready for submission** | **NO** | Follows from the above |

## 2. State inventory (Part 1)

Branch `scientific-revision-medvedeva`, commit
`2ffb4669ab44a560f8c24be89963d386d14c70ee`. **No git remote is configured** and
no upstream exists — verified, not assumed. Working tree has **no modified
tracked file**; two untracked entries (`PROJECT_CLEANUP/` and a stale Word lock
file) are pre-existing and not products of this project's build.

| Version | Markdown | DOCX | PDF |
|---|---|---|---|
| NARGAB | 66,067 B | 61,981 B | **absent before this audit** |
| Scientific Reports | 58,779 B | 59,388 B | **absent before this audit** |
| PLOS ONE | 65,701 B | 61,904 B | **absent before this audit** |

SHA-256 for every file is in `submission_readiness_manifest.json`. **The three
baselines are byte-identical to commit `2ffb466`**; the audit changed none of
them. The three PDFs it rendered for inspection were written to
`rendered_pdf/`, outside the baseline directories, for exactly that reason.

The originally submitted manuscript remains at
`7b3960acb7957efaa7a76893d27ca4db384a2448f680f3b84b227fc049e7b430`, unchanged.

### Word counts under each journal's own counting rule

| | NARGAB | Sci Reports | PLOS ONE |
|---|---:|---:|---:|
| title | 20 w / 165 ch | 17 w / 139 ch | 22 w / 186 ch |
| abstract | 301 w | **194 w** (cap 200) | **297 w** (cap 300) |
| main text excl. abstract, Methods, refs, legends | 4,997 w | **4,248 w** (cap 4,500) | 4,880 w |
| references | 32 | 32 (cap 60) | 32 |

NARGAB publishes no limits for a Standard Paper, which was verified rather
than assumed.

## 3. The five FAILs

| # | Finding | Where |
|---|---|---|
| 1 | **CR-01 — 113 of 124 code files are unpublished.** The public repository holds the original 7-script pipeline only; every main figure and table is produced by unpublished code | `code_release_readiness.md` |
| 2 | **CR-02 — the public repository does not represent the final workflow.** Its `main.nf` orchestrates the original 5 processes; the revision is a second, larger phase absent from it | `code_release_readiness.md` |
| 3 | **CR-08 — the pinned environment cannot be installed from clean.** `pip install -r requirements.txt` on Python 3.14 fails: `numpy==2.2.6` has no wheel and its source build errors. The pins are Python-3.10.12-specific and nothing says so as a prerequisite | `code_release_readiness.md` |
| 4 | **G4 — the Scientific Reports version lost both explicit "moderate stability is not replication" statements.** They lived only in the canonical Abstract and Conclusions, the two sections that version rewrote and folded away | `reproducibility_audit.md` D-01 |
| 5 | **NARGAB's code-availability statement asserts in the present tense that unpublished code is already public** | `visual_manuscript_QA.md` §5 |

Findings 4 and 5 have minimal corrections specified in
`proposed_corrections.md` (C-01, C-02) and are **not applied**, per Part 10.

## 4. Four discrepancies that were audit defects, not manuscript defects

Recorded rather than quietly dropped, because each would otherwise read as a
manuscript problem:

- **G6** appeared to fail in all four documents. The forbidden pattern matched
  the correctly hedged sentence *"Not because lncRNAs were tested and found
  null, **but because** most of them could not be tested at all."* Regex
  lookahead corrected; all four pass.
- **Eight references appeared uncited** in all three PDFs. The manuscript cites
  `[3-8,30,31]`; Word's justification makes it extract as `[3 -8,30,31]`.
  All 32 references are cited.
- **Figures 3 and 5 appeared mismatched to their legends.** The source mapping
  was right in every case; the check's key phrase was outside its search
  window and `False-discovery` extracts as `False -discovery`. The Stage 15
  re-mapping holds.
- **Main-text word counts** differed from the build report by 274 words for two
  variants: the builder omits a separate Limitations section from its total.
  Only the variant with an actual limit was counted correctly, so no decision
  was affected. Fix proposed as C-05.

## 5. What a clean environment did and did not prove

A fresh virtual environment was built outside the project tree and the pinned
requirements were installed into it. The pins **failed**. Installing
current-compatible versions instead — pandas 3.1.1, numpy 2.5.5, scipy 1.18.1,
all **newer** than the pins — the numerical gate then re-derived **89 of 89
claims for all four documents**.

That is a genuinely strong result: the verification is robust to library drift,
which is more than the pins promise. It is **level 4 of 5**. It is not evidence
that the pipeline re-executes, nor that the 17 committed outputs regenerate.

**The documented reference environment could not be instantiated at all.** WSL
— where Python 3.10.12 and R live — failed mid-audit with
`Wsl/Service/CreateInstance/HCS_E_CONNECTION_TIMEOUT` and did not recover. A
full clean-environment pipeline run was therefore impossible here and is
reported NOT VERIFIED rather than estimated.

## 6. Change control (Part 10)

- No scientific number, analysis, conclusion, threshold or interpretation was
  altered.
- The three manuscript baselines were **not modified** — hashes confirm it.
- Six genuine defects are recorded with minimal corrections in
  `proposed_corrections.md`; **none is applied**.
- The originally submitted manuscript, all historical stage directories, audit
  records and source data are intact.
- **The Word lock file `~$nuscript-FINAL (2).docx` was left untouched.** It was
  inspected, not deleted: created 26 November 2026 (before this audit), 162
  bytes, and `Get-Process WINWORD` returned nothing. It is very probably stale,
  but the brief requires certainty before deletion and "no process is using it"
  cannot be fully established from a process check alone. The file it belongs
  to is verified byte-identical to its Stage-0 hash, so nothing was harmed.
  **Recommendation: the user may delete it.**
- Nothing was pushed, published, submitted, e-mailed or distributed. No remote
  was created. No publisher or journal was contacted.
- No test was weakened, removed or bypassed. Four **audit** check definitions
  were corrected where they produced false positives, each documented in §4.

## 7. Deliverables

All under `results/revised/submission_readiness/`:

| File | Contents |
|---|---|
| `submission_readiness_report.md` | this file |
| `code_release_readiness.md` | the 13-row release-readiness matrix; the five reproducibility levels |
| `reproducibility_audit.md` | 89/89 × 4 documents; the nine guards; the five-entry discrepancy log |
| `visual_manuscript_QA.md` | 133 checks; what is structural and what is NOT VERIFIED |
| `journal_compliance_matrix.md` | 13 requirements × 3 journals, with sources and retrieval date |
| `APC_and_waiver_assessment.md` | APCs, country policy, waiver timing, author questions |
| `author_decisions_consolidated.md` | the 6 open decisions; blocking matrix; proposed status corrections |
| `final_journal_recommendation.md` | revised conditional ranking and decision table |
| `proposed_corrections.md` | six minimal corrections, none applied |
| `submission_readiness_checks.csv` / `.json` | all 210 checks, machine-readable |
| `submission_readiness_manifest.json` | SHA-256 for all sources, rendered documents and reference files |
| `state_inventory.json` | Part 1 inventory |
| `guard_audit.json`, `visual_qa_checks.json` | raw per-check results |
| `rendered_pdf/` | the three PDFs rendered for inspection, outside the baselines |
| `release_candidate/` | local only: pre-release checklist, draft dependency manifests, R dependency extraction, proposed README, path fix |

## 8. The single highest-value action

**Publish the revision code.** It unblocks the best-fitting journal (NARGAB),
satisfies PLOS ONE's deposition expectation, strengthens a Scientific Reports
submission at no cost, and is the only blocker that is purely an author
decision rather than work waiting on information. The sequencing is in
`release_candidate/PRE_RELEASE_CHECKLIST.md`.

Until it happens, `final_journal_recommendation.md` recommends **Scientific
Reports** as the first submission — on blockers and cost, not on Impact Factor.
