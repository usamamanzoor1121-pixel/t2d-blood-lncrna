# Repository reconstruction — internal report

Internal record. Not part of the public scientific narrative.

---

## A. Scientific identity

**The repository now presents one completed investigation:** a cross-cohort
analysis of whole-blood transcriptomic data in type 2 diabetes, focused on the
reproducibility, statistical robustness and testability of lncRNA signals —
seven public whole-blood cohorts, 456 samples (239 T2D, 217 control), with a
null primary result and quantified sensitivity.

The README was rebuilt to carry all sixteen required sections, including three
it previously lacked: a figure and table guide, an explicit software and
environment table, and explicit licence and contact sections. Its scientific
content was carried over verbatim where already verified, so no number moved.

**README and documentation agree with the final scientific narrative**, and
that agreement is now machine-checked rather than asserted:
`check_repository_integrity.py` passes 69 checks across 21 public documents,
covering forbidden claims, required distinctions, correct figures, resolvable
references and valid commands.

### The single most damaging thing found

`RESULTS_SUMMARY.md` was **live on the public GitHub repository**,
byte-identical to its September state, and contradicted the completed analysis
on four counts. Most seriously, its Figure 4 caption read:

> genomic inflation λ=1.08 — **confirms the null result reflects real absence of
> signal**, not broken statistics

That is precisely the inference the study spends several sections refusing. It
also described the dataset as "final, 8/8 cohorts" and 466 samples as the
analysis, presented directional concordance as "the visual case" for a
positive finding, and framed the work as an extension adding "a genome-wide
lncRNA layer" rather than a reproducibility assessment.

It is now archived with a labelled header and a four-row table of exactly which
statements the completed analysis does not support, at
`docs/archive/RESULTS_SUMMARY_2026-09.md`, and removed from the repository root.

## B. Cleanup

Nothing was deleted without a reference check, and no wildcard deletion was
used.

| Action | Item | Reason |
|---|---|---|
| **Archived, then removed from the tree** | `RESULTY_SUMMARY.md` → `docs/archive/RESULTS_SUMMARY_2026-09.md` | Superseded and scientifically wrong (above). Retained because internal records cite it and deleting evidence of what was previously reported would be worse than labelling it. Every reference to it is in internal documents discussing it as a historical artefact; no script, workflow or manuscript depends on it. |
| **Created** | `docs/figure_guide.md` | A genuine gap: no figure guide existed, and the figure filenames (`Fig_S7f_…`) do not match the manuscript numbering (Figure 3). Generated from the provenance registry by `build_figure_guide.py` so it cannot drift. |
| **Created** | `docs/R_DEPENDENCIES.md` | The R dependency documentation existed only inside an internal release-candidate directory, and `docs/software_environment.md` linked to it as if it were a sibling — a broken link and a real reproducibility-documentation gap. |
| **Created** | `scripts/manuscript/check_repository_integrity.py`, `build_figure_guide.py`, `remove_em_dashes.py` | Section D and the em-dash request. |
| **Added to `.gitignore`** | `Manuscript-FINAL*.docx`, `~$*`, `~WRL*.tmp`, `PROJECT_CLEANUP/` | Author working drafts and editor lock files were untracked but not ignored, so a future `git add -A` would have swept them into a commit. |
| **Reworded** | `.gitignore` comment | Contained the last surviving historical-version framing in a tracked public file ("the original motif run"). |
| **Retitled** | two rows of `stage10_figure_table_audit.tsv` | "Original candidate list…", "Stability of the original candidates" → "previously proposed", matching the manuscripts. |
| **Hash refreshed** | `stage10_figure_table_audit.tsv`, Table 5 | Table 5's registered source asset *is* `docs/manuscript_revised.md`, so its provenance hash tracks the whole manuscript. The manuscript changed deliberately; the guard still fails on any unrecorded change. |
| **Left untouched, uncertain** | `data/figures/Fig1…Fig4` | Outputs of `05_generate_figures.py`, which remains in the repository. Not manuscript figures. Kept and disambiguated in the figure guide rather than deleted. |
| **Left untouched, uncertain** | `logs_*.txt` (33 files), `Manuscript.docx`, `nextflow`, `__pycache__/`, `venv/`, `PROJECT_CLEANUP/` | All untracked and gitignored, so already outside the repository. No action needed; recorded here for completeness. |
| **Left untouched** | `results/revised/stage10…stage15/` (310 files, ~34 MB) | Internal packaging freezes whose hashes four test suites verify. 217 of the 252 tracked PNGs are duplicate copies carried by these packages, but they are build outputs of the internal packaging, and deleting them would break the suites that pin them. Excluded from the public release instead. |

**Nothing was deleted outright.** The one file removed from the tree was
archived first, in full, byte-identical.

## C. Reproducibility

Audited against what the repository actually supports, not what would be
convenient to claim.

### What can be reproduced, verified by running it

| Level | Claim | State |
|---|---|---|
| 1 | The verification gates pass | **VERIFIED** — 7 gates, 1,163 Python checks, 0 failures |
| 4 | Every manuscript number re-derives from a committed output | **VERIFIED** — 87 of 87, and separately against each of the three journal variants |
| — | The R Welch's t-test path matches the Python implementation | **VERIFIED** — `test_welch_equivalence.R`, agreement to <1e-14 across all cohorts |
| — | Every R script parses | **VERIFIED** — `syntax_check.R`, 19 of 19 |
| — | The Hobotnica implementation matches reference behaviour | **VERIFIED** — `test_hobotnica_reference.R`, after installing the package from its pinned commit |

### What cannot

| Item | State | Why |
|---|---|---|
| `test_hobotnica_pipeline.R` | **NOT RUN** | It asserts that scores do not depend on `n_cores` by running the scorer with four cores, and the parallel path uses `parallel::mclapply`, which needs a Unix fork. It halts before its first assertion on Windows. Needs a Linux or macOS host; WSL is unavailable here (`HCS_E_CONNECTION_TIMEOUT`). Reported as not run, **not** as passed. |
| `syntax_check.R` pass 2 (undefined globals) | **SKIPPED by the suite itself** | Needs edgeR, limma, DESeq2 attached |
| Level 2 (pipeline executes), 3 (intermediates regenerate), 5 (independent clean-environment reproduction) | **NOT VERIFIED** | Graded honestly in `docs/reproducibility.md`; unchanged by this pass |

### Hobotnica installed during this pass

The author asked for it to be installed, and it was. `scripts/setup/install_hobotnica.sh`
is a bash script expecting a Linux R, so the steps were run directly against the
Windows R 4.4.2 installation: the clone was confirmed at the pinned commit
`6e2941ec7225a390c3985c40b7a3fb5b47279f18`, **both source checksums verified**,
`doParallel` (with `foreach` and `iterators`) installed from CRAN, and
`R CMD INSTALL` produced **Hobotnica 0.1.0**.

That moved `test_hobotnica_reference.R` from NOT RUN to **PASS**, including its
key calibration assertion that a chance-level H-score on this implementation is
~0.501 and not 0.

### Commands actually tested in this pass

Every command in the README's verification block was executed: the numerical
gate, the consistency gate, the repository-integrity gate (and its self-test),
and the historical-language scan. Also executed: the preserved-facts gate, the
cross-section audit, the rendered-document QC, the journal-variant builder, the
figure-guide builder, all eleven Python suites, and all four R suites. The
documented commands resolve — `check_repository_integrity.py` asserts that
every command named in a public document names a file that exists.

### What bounds R-side reproducibility

Both pre-existing, both now stated in `docs/R_DEPENDENCIES.md`, the README and
the manuscript's availability statement:

1. ~~Hobotnica's upstream commit is recorded nowhere.~~ **This was wrong, and
   the error was mine.** `scripts/setup/install_hobotnica.sh` pins commit
   `6e2941ec7225a390c3985c40b7a3fb5b47279f18` and verifies the sha256 of
   `R/Hobotnica.R` and `R/utils.R` before installing. The claim was inherited
   from an older audit and I repeated it today in `docs/R_DEPENDENCIES.md`, the
   README and the manuscript's availability statement before checking the setup
   script. All four have been corrected. The package has since been installed
   from that pinned commit, both checksums verifying, which moved
   `test_hobotnica_reference.R` from NOT RUN to **PASS**.
2. **No R version, no `renv.lock`, no `sessionInfo()`.** Bioconductor packages
   pin to a Bioconductor release which pins to an R minor version, so "edgeR"
   without a version is not reproducible.

A third, narrower point: `install_nextflow.sh`, `docs/software_environment.md`
and `data/pipeline_report.html` contain hard-coded `/mnt/d/…` paths. Already
disclosed in `software_environment.md`.

## D. Scientific integrity

### Numerical and consistency checks

| Gate | Result |
|---|---|
| `validate_manuscript_numbers.py` | **87 of 87** claims re-derived from a committed output |
| the same gate against each journal variant | **87 of 87** × 3 |
| `check_manuscript_consistency.py` | **22 of 22** |
| `audit_cross_section_consistency.py` | **0 discrepancies** |
| `check_preserved_facts.py` | **17 of 17** facts in all 4 manuscripts |
| `scan_historical_language.py` | **0 findings** across 4 manuscripts + 12 public documents |
| `qc_rendered_documents.py` | **42 of 42** |
| `check_repository_integrity.py` | **69 of 69** across 21 public documents |
| Python suites (11) | **1,163 pass / 0 fail** |

### The new integrity checker, and why it was briefly worthless

`check_repository_integrity.py` covers the public-facing surface the numerical
gate never looked at. It checks 19 forbidden claims, 4 required distinctions, 4
number-correctness rules, and mechanical integrity of every reference and
command.

Separating a claim from its denial is the whole difficulty, because in this
corpus **the denials are the findings**. Two versions were wrong in opposite
directions, and both are recorded in the script:

- Scoping negation to the whole **sentence** was too generous. It reported a
  clean repository while `RESULTS_SUMMARY.md` said λ "confirms the null result
  reflects real absence of signal, **not** broken statistics" — the unrelated
  "not" excused the claim.
- Using `[^.]` as the within-sentence filler was too strict. The prose is full
  of decimals, so a class excluding every period cannot step over "1.08", and a
  pattern anchored before a number could never reach its object.

It also needed structural awareness: `interpretation_and_limitations.md`
carries a two-column table whose left column is a list of overclaims printed in
order to be refuted, with the refutation in the **column header** — far outside
any negation window. Those tables are removed before scanning.

A `--self-test` mode now pins both directions: **17 claims caught, 13 real
denials from this corpus correctly ignored.** Without it the checker could
silently become vacuous again, which it had already done once.

### Verified detection

Run against the pre-archive `RESULTS_SUMMARY.md`, the checker flags 3
violations — the λ-proves-absence claim and two cohort-count framings. That is
the evidence it is not vacuous.

### Figure and table verification

All **48** registered assets (7 main figures, 24 supplementary, 7 main tables,
10 supplementary) exist, and every one matches the md5 recorded when it was
registered. 252 tracked PNGs reduce to **35 unique by content**; the 217
duplicates are per-package copies carried by the internal submission freezes,
and the canonical copies live in the analysis directories.

### Test failures encountered, and their resolution

Eight suite failures arose from the two intended changes. None was resolved by
deleting a check.

| Check | Treatment |
|---|---|
| `test_stage10` Table 5 asset hash | hash refreshed; the guard still fails on unrecorded change |
| `test_stage13` ×2, `test_journal_variants` ×3 — `AUTHOR QUERY — AD-0x` needles | **re-pointed** to the colon form, accepting the older dash forms too, so the check is about the query being present rather than dash typography |
| `test_stage14` "says which code is not yet public" | **inverted** — the code is now public, so the old assertion would require a false statement; it now asserts the code IS there and that no stale "not yet public" wording survives |
| `test_stage14` "release is conditioned on author approval" | **inverted** — release has happened; it now asserts the superseded promise is gone and that the remaining real limits (no DOI) are stated |

## E. Release readiness

| Dimension | Assessment |
|---|---|
| **Scientific documentation** | **READY.** 21 public documents, 69 integrity checks, 0 unsupported claims, 0 broken references, 0 historical-version language. |
| **Computational reproducibility** | **PARTIAL, and documented as partial.** Levels 1 and 4 verified; levels 2, 3 and 5 not verified. Two R suites cannot run at all. The repository does not claim otherwise anywhere. |
| **Code completeness** | **COMPLETE for this project's own code**; the analysis code is in the release. Third-party R packages are not redistributed, deliberately. |
| **Licensing clearance** | **NOT CLEARED, and flagged.** MIT covers this project's code only. **Hobotnica's upstream `DESCRIPTION` declares MIT while its `LICENSE` file is GPL-2** — an unresolved third-party conflict, which is why the package is fetched at install time rather than vendored, and why installing it during this pass changed nothing about that position. Stated in the README, `R_DEPENDENCIES.md` and the manuscript. It is not this project's to resolve. |
| **Manuscript alignment** | **ALIGNED.** One coherent study across the canonical manuscript and all three variants; shared content byte-identical; 87/87 in each; all 15 limitations and all 17 protected facts present; no claim of preregistration; no implication of acceptance or publication. |
| **Public-release readiness** | **READY for the curated release defined below.** Not ready as a whole-tree publish, because the tree contains confidential correspondence. |

### Open author decisions — unchanged except one, which the author resolved

| Decision | State |
|---|---|
| **AD-01 code release** | **RESOLVED by the author**, who authorised publication during this pass. The manuscript's availability statement was updated accordingly, and the superseded "will be released on author approval" promise removed. |
| AD-02 authorship | **OPEN** — query present in all four manuscript documents |
| AI-use disclosure wording | **OPEN** — journal-neutral placeholder, marked not final |
| Funding / competing interests | **OPEN** — now reads "to be supplied by the authors" rather than implying a carried-forward approval |
| Journal selection | **OPEN** — no journal selected, so no journal's required AI-use wording can be applied |
| DOI | **NOT MINTED**, and not claimed anywhere |

## F. Git status

| | |
|---|---|
| Starting commit | `0e91d4f1be15255d52eeb4ff4cdf6cf8a1c39801` |
| Starting branch | `scientific-revision-medvedeva` |
| Starting working tree | 1 modified file (`manuscript_plos_one.docx`, author-edited), 4 untracked (`PROJECT_CLEANUP/`, two Word lock files, one temp file) |
| Remote at start | **none configured** — `.git/config` had no `[remote]` section, no `refs/remotes`, no `FETCH_HEAD` |
| `main` at start | `2a9cf4b`, 6 commits, identical tree and README to the public GitHub repository |
| Branch relationship | `scientific-revision-medvedeva` is **71 commits ahead** of `main`, 0 behind |

### Repository identity — confirmed, with a material finding

The local repository **is** the T2D whole-blood lncRNA project and **does**
correspond to `github.com/usamamanzoor1121-pixel/t2d-blood-lncrna` — but only at
`main`. Verified by fetching the public repository: 6 commits, default branch
`main`, and the identical 17 top-level entries and README as local `main`.

**The 71-commit reanalysis has never been published.** No remote was ever
configured locally. Everything the completed study consists of was absent from
the public repository, which still described "8 real public GEO cohorts (466
samples), extending Tkachenko et al. 2025 with a genome-wide lncRNA layer and
HOCOMOCO promoter motif analysis".

One other local project shares a similar name — `D:\Cancer
research\SC_RNA_Seq\lncrna-t2d-monocyte` — and is **a different study** (monocyte
single-cell, its own GitHub repository). It was not touched.

### Credential exposure — two findings, both requiring action by the author

1. A GitHub personal access token was pasted into the session in plaintext,
   twice across this project. **It must be revoked**; it is in conversation
   history.
2. **A second, different token is stored in plaintext on disk** in the unrelated
   monocyte project's `.git/config`, embedded in its remote URL
   (`https://usamamanzoor1121-pixel:ghp_…@github.com/…`). It is used on every
   push from that repository. That project was not modified here, but the
   exposure should be cleared with `git remote set-url` and the token revoked.

No credential is committed in **this** repository: a scan for real token
strings, private-key blocks and password assignments across every tracked file
returns zero. The two files that match a token *pattern* are audit documents
naming the patterns they searched for.

### The public release, and what it deliberately excludes

Pushing the working branch is **not** an option, and this is the central
release-design constraint: `docs/review/medvedeva_review_2026-11.md` is a named
supervisor's private scientific review, reproduced verbatim, and it was
committed in `fe0f588` and `3011320`. Pushing that branch would publish it
permanently in history, regardless of any later deletion.

The release is therefore a **curated snapshot committed onto `main`**, which
keeps the public repository's history to its own 6 commits plus the release,
rewrites nothing, and never admits a confidential blob into the public
repository at all.

**Excluded from the public release:**

| Excluded | Reason |
|---|---|
| `docs/review/` | A named third party's private scientific review, verbatim. Confidential. |
| `docs/stage10_response_to_reviewer.md` | The response to that review. Internal correspondence. |
| `tests/test_stage10.py` … `test_stage15.py` | Audit internal packaging rather than the science, and several read the document above. |

Everything else is published, including the internal development records under
`docs/`, which `docs/README.md` fences explicitly under "Internal development
records — not the study". Retaining and separating them is what the brief asks
for; deleting them would discard provenance, and several are read by the
verification gates at run time.

**The excluded set was validated by simulation.** With those nine paths removed,
a clone reports: numerical gate 87/87, consistency 22/22, repository integrity
69/69, cross-section 0, preserved facts 17/17, historical language 0, rendered
documents 42/42, and 380 suite checks passing with 0 failures.

Three couplings had to be fixed for that to be true, each an improvement in its
own right:

- **The numerical gate read the confidential document unconditionally** — making
  the repository's most important verification impossible to run from a public
  clone. **Zero of its 87 claims are checked against that document**; the read
  was vestigial. Now guarded.
- `check_manuscript_consistency.py` had the same unconditional read. Now guarded.
- `test_stage10.py` read it at three sites. Now guarded, reporting a skip rather
  than a failure.

### Author edits to the PLOS ONE .docx

The working tree arrived with `manuscript_plos_one.docx` modified by hand in
Word. **21 edits** were found, all of one kind: removal of contrastive "rather
than X" clauses.

Six are safe to adopt. **Fifteen delete content, and five of those remove
qualifications on the protected list** — the xCell enrichment-score caveat, the
exploratory/confirmatory distinction, the untestable-versus-tested-null
distinction, the motif-mechanism denial, and the individual-dataset-reanalysis
distinction. One deletes an unresolved `AUTHOR QUERY` block.

An automated port was attempted and **reverted**: replacing minimal changed
fragments is unsound when fragments like `'group '` and `'— '` are not unique,
and first-match replacement corrupted "disease-complication subgroups" into
"subs", unbalanced two em-dash pairs, and rewrote the very
exploratory/confirmatory clause marked as protected. Both files were restored
from `0e91d4f` and verified identical.

A byte-identical copy of the author's file is preserved at
`author_edited_artifacts/manuscript_plos_one_AUTHOR-EDITED.docx`, with the full
decision list in `PORT_DECISIONS.md`. The rebuild required by the em-dash
change has since regenerated the tracked `.docx`; the author's version survives
only in that preserved copy. **Until the adopted wording is in the markdown
source, no rebuild will carry these edits.**

### Em-dash removal

At the author's request, **71 em-dashes** were replaced across the four
manuscript documents with the mark the grammar called for: parentheses where
the aside already contained a comma, comma pairs otherwise, colons in headings
and table cells, commas before non-clause openers and semicolons before
independent clauses. Thirteen further corrections were applied by hand where the
classifier chose a semicolon that read wrongly.

**Deliberately not touched:** hyphens in compounds ("whole-blood"), hyphens in
gene identifiers (`BAIAP2-DT`), en-dashes in numeric ranges (75–98%,
0.011–0.579) — mangling those would corrupt reported values — and en-dashes in
`Benjamini–Hochberg`, `case–control`, `gene–method`, `motif–gene`, where the
en-dash is correct typography.

Zero em-dashes remain in the four manuscripts. All 87 numerical claims still
trace, in the canonical manuscript and in each variant.

### Nothing pushed without authorisation

The user explicitly authorised publication during this pass. No history was
rewritten, no branch deleted, no force-push used, and the working branch was not
pushed.
