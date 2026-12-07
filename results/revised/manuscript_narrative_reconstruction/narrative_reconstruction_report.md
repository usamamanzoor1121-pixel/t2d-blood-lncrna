# Narrative reconstruction — report

**Scope.** Remove historical analytical versions, revision narratives and
internal development commentary from the manuscript, so that the canonical
manuscript and all three journal variants read as one completed scientific
study. Nothing about the analysis, the numbers, the thresholds or the
limitations was permitted to change.

**Status: complete.** All four manuscript sources and all four rendered
documents are current and validated. Nothing is outstanding.

---

## 1. What was wrong

The manuscript carried a second, parallel narrative alongside the science: an
account of its own development. It appeared in at least five distinct forms.

| Form | Example location |
|---|---|
| An explicit original-versus-revised frame | Methods §2 preamble |
| Dual reporting of an earlier and a current value for the same quantity | §3.11 literature panels, figure legends |
| Internal verification apparatus described as methodology | Methods §2.9 |
| A defensive explanation of why the study is not preregistered | Methods §2 preamble |
| This study's own analysis named as a revision of itself | "the revised synthesis", "the revised published criterion", "the original null" |

The paragraph the brief quoted was not an isolated lapse. A semantic audit of
all four documents returned **49 passages** across every major section:

| Document | Findings |
|---:|---|
| canonical | 15 |
| NARGAB overlay | 12 |
| PLOS ONE overlay | 14 |
| Scientific Reports overlay | 8 |

By section, the heaviest concentrations were the Discussion (10) and the
Statements (10) — not the Methods, where the brief's example sat. The full
table, with each passage classified, is in
[`historical_language_audit.md`](historical_language_audit.md).

## 2. What was done

**92 edits** were applied and logged: **54** to the four manuscript documents
(`N-01` … `N-54`), **37** to the public scientific documentation (`P-01` …
`P-40`), and **1** to a provenance record whose hash the edits invalidated
(`A-01`). By disposition: 87 rewrites, 4 remove-and-rewrites, 1 outright
removal.

Every edit is recorded with its before text, its after text and its reason in
[`change_manifest.csv`](change_manifest.csv) and `edits.json`.

The two structural removals were:

- **§2.9 "Reproducibility"'s claim-audit paragraph** (`N-05`) — a description of
  the project's own verification gate and its claim-to-evidence table. The
  substance a reader needs, that every reported number derives from a committed
  output, moved into the data and code availability statement (`N-18`), where
  availability statements belong. The gate and its table still exist, still run,
  and are still asserted by the test suites; they are simply no longer presented
  as part of the study's methodology.
- **§3.11's original-versus-revised reconciliation paragraph** (`N-14`) — a
  side-by-side of earlier and current p-values for the same genes. The current
  values were retained in place; the earlier ones were removed, because a paper
  reports what its analysis found, not what a previous run of it found.

The rest were rewrites. Where a passage carried a real methodological fact in
developmental clothing, the fact was kept and the clothing removed. The clearest
case is the preregistration paragraph, treated in §4.

## 3. Methods §2 — the paragraph the brief quoted

Before:

> The original analysis and the revision are distinguished throughout. Each
> revision stage's design was committed to version control before that stage's
> results existed, so the ordering is independently checkable. **This is
> nonetheless not a preregistration**, and nothing here should be described as
> preregistered: the data had already been analysed once…

After:

> This is a secondary analysis of primary expression data from public cohorts;
> no new samples were generated and no experimental validation was performed.
> The procedures below describe the analysis as conducted. Analyses that are
> exploratory rather than confirmatory are identified as such where they are
> reported, and the leave-one-cohort-out stability criteria were fixed before
> the leave-one-cohort-out analyses were run.

Four things changed and one did not.

- The original-versus-revised frame is gone.
- The version-control chronology is gone. It was evidence for an internal audit,
  not a method.
- The defensive preregistration passage is gone.
- The study type is stated plainly, which is what a Methods preamble is for.
- **The methodological fact survives**: the stability criteria were fixed before
  the analyses that use them. That is a real property of the work and a reader
  is entitled to it. It is now stated as a fact about the analysis rather than
  as a defence of a process.

## 4. The preregistration tension, resolved without either mistake

There were two ways to get this wrong.

- **Claim prespecification the study does not have.** The study is not
  prospectively registered. Saying or implying otherwise would be a false claim.
- **Explain at length why it is not.** That is the defensive development
  narrative the brief rejects, and it is what the manuscript was doing.

The resolution is the middle statement: name the advance specification that
genuinely exists (the stability thresholds predate the leave-one-cohort-out
analyses) and say nothing about registration at all. The word "preregistration"
and its variants now appear **nowhere** in any of the four manuscripts.

This is held in place by a gate rather than by good intentions.
`check_manuscript_consistency.py`'s disclaimer-presence check was **replaced by
an absence check** over the whole manuscript: any claim of prospective
registration now fails the gate.

## 5. The three journal variants

The variants are generated, not hand-maintained: Methods, Results, Limitations,
figure legends, table notes and references are carried through **verbatim** from
the canonical manuscript, and only the title, abstract, introduction,
discussion, conclusions and statements come from each journal's overlay. A
number therefore cannot differ between variants by construction.

Seventeen of the 54 manuscript edits were applied to the overlays, because the
Discussion, Conclusions and declarations are overlay-owned. Scientific Reports
folds Limitations into its Discussion, so its overlay carries its own copy of
the limitation list; edit `N-54` keeps that copy word-for-word identical to the
canonical list after `N-50`.

Details and the cross-variant comparison are in
[`cross_journal_consistency.md`](cross_journal_consistency.md).

## 6. Gate and test coupling — what it cost, and what was not done

Two numerical claims existed **solely** to enforce the original-versus-revised
comparison: they required the manuscript to print the earlier analysis's figures
for three genes. The gate's own comment said so. With the comparison removed,
the claims had no referent.

They were **retired with their reasoning recorded in the gate's source**, not
silently dropped. The gate's claim count is therefore **87, not 89**. This is
not a relaxation: no data changed, no threshold moved, and the 87 remaining
claims are re-derived from committed outputs exactly as before. The two retired
claims asserted the presence of text that a completed paper should not contain.

Across the test suites the same doctrine was applied throughout — **a check was
never deleted to obtain a pass**:

| Suite | Check | Treatment |
|---|---|---|
| `test_stage12`, `test_stage13` | dual-reporting of earlier and current values | **inverted** — now asserts the earlier values have *not* crept back |
| `test_stage15` | preregistration-disclaimer presence | **inverted** — now a whole-manuscript absence check |
| `test_stage15` | §2.9 describes the claim audit | **re-pointed** to the availability statement |
| `test_stage15`, `qc_rendered_documents` | DOCX properties cite the claim-audit table | **inverted** — properties must describe the study and carry no internal audit pointer |
| `test_stage11` | GABPB1-AS1 disposition paragraph | **re-pointed** to the reworded sentence opening; every figure in the paragraph still asserted |
| `test_stage14` | availability names what is public | **re-pointed** to the concrete component name, which is strictly more specific |
| `test_journal_variants` | — | **two new checks added** (§7) |

## 7. The removal is now enforced, not just performed

Two new standing gates were added, because an editorial pass that is not
enforced decays.

- **`scripts/manuscript/scan_historical_language.py`** — 21 pattern families
  over the four manuscripts and twelve public scientific documents. It reads
  whole documents, so a phrase split across wrapped lines is still found. It
  deliberately does not flag references to the published literature this study
  assesses, nor a section that declares itself an internal development record.
  Current result: **0 findings**.
- **`scripts/manuscript/check_preserved_facts.py`** — the other half of the same
  requirement. Removing prose is the easiest way to lose a qualification, so all
  **17** named scientific facts are checked as disjunctions of the phrasings the
  documents actually use, and the prohibitions among them are checked both ways.
  Current result: **17 of 17 in all four manuscripts**.

Both are run by `tests/test_journal_variants.py`, so neither can be skipped.

## 8. Rendered output — one item outstanding

The shared markdown-to-DOCX renderer had a real defect, found by this task's own
rendered-document inspection and fixed: a wrapped list item became several Word
paragraphs, so the tail of a numbered Limitation rendered as an orphaned,
un-indented paragraph outside the list. Limitation 13 read, across a paragraph
break, "…by the run that first" / "produced them and were re-fetched". Folding
continuation lines back into their item removed 13 spurious paragraphs from the
canonical DOCX (192 → 177) and every remaining lowercase continuation is a table
cell. The DOCX document properties, which travel to the journal with the file,
also pointed at an internal audit table; they now describe the study.

| Deliverable | State | Size / pages |
|---|---|---|
| canonical `manuscript_revised.docx` | **regenerated** | 177 paragraphs, 60,384 bytes |
| canonical `supplementary_tables.xlsx` | **regenerated** | 16 data sheets + README |
| NARGAB `.docx` + `.pdf` | **regenerated** | 61,133 bytes / 21 pp |
| Scientific Reports `.docx` + `.pdf` | **regenerated** | 58,670 bytes / 19 pp |
| PLOS ONE `.docx` + `.pdf` | **regenerated** | 61,019 bytes / 21 pp |
| all three variant markdown sources | **regenerated**, gate 87/87 each | — |

The NARGAB `.docx` was initially blocked: two `WINWORD` processes started
2 December held it open (`PermissionError`, live `~$nuscript_nargab.docx` lock).
Per the standing instruction the lock was left untouched and reported rather
than deleted. Word was subsequently closed, the lock cleared, and the file was
rebuilt and re-rendered — NARGAB's PDF went from 22 pages to 21, and its text
layer no longer contains "preregist", "original analysis" or "revised
synthesis", all three of which the stale render still had.

`--skip-docx-for <slug>` was added to the builder during the block so the other
two journals could be rebuilt around it. It is not needed now and is kept only
for the next time a file is held open.

Markdown artefacts across all four DOCX and all three PDFs: **zero** backticks,
bold markers, italic markers, table pipes or HTML comments.

## 9. Validation

| Gate | Result |
|---|---|
| numerical claims, canonical | **87 of 87** traced to a committed output |
| numerical claims, each variant | **87 of 87**, all three |
| internal consistency | **22 of 22** |
| rendered documents | **42 of 42** |
| cross-section consistency | **0 discrepancies** |
| historical-language scan | **0 findings** (4 manuscripts + 12 public docs) |
| preserved scientific facts | **17 of 17** in all 4 manuscripts |
| test suites | **1,161 pass / 0 fail** across 11 suites |

Journal limits all respected: NARGAB 4,663 main-text words (no limit);
Scientific Reports title 17 words, abstract 194, main text 4,191 (limits 20 /
200 / 4,500); PLOS ONE title 186 characters, abstract 299 (limits 250 / 300).

Per-fact and per-claim evidence: [`numerical_validation.md`](numerical_validation.md).
Narrative validation, questions 1–10: [`final_editorial_assessment.md`](final_editorial_assessment.md).

## 10. Methodological ambiguity encountered, and how it was handled

The brief asks that genuine ambiguity be reported rather than resolved by
invention. One arose.

**Two different things were called "the original".** The manuscript used the
word both for the **published prior meta-analysis** (Tkachenko et al. 2025,
reference [1]) — which this study assesses, and which is ordinary scientific
discussion — and for the **authors' own earlier run** of their own analysis,
which is development history. The two needed opposite treatment, and a keyword
pass would have damaged the first while cleaning the second.

They were separated by reading each passage. Prior published work is now named
as *published* or *prior*; the authors' own earlier run is not referred to at
all. Four passages that could have been read either way were made explicit
rather than deleted:

| Passage | Resolution |
|---|---|
| "§3.2 The original null is confirmed" | "The **published** null is confirmed" — it is the prior paper's null |
| "the promoter-motif interpretation offered previously" | "reported in the **prior meta-analysis**" |
| "re-running the original assembly pipeline on the original reads" | "re-running **that study's own** assembly pipeline on **its own** reads" — it is Wang et al.'s |
| "approval and consent were obtained by the original studies" | **kept** — standard ethics wording; it means the source GEO studies |

One further ambiguity was resolved against the committed output rather than by
assumption: "the one original candidate that **the revised synthesis** does
return" now names the synthesis directly — the fixed-effect inverse-variance
synthesis, confirmed from `padj_fe_stratum` in
`results/revised/meta_analysis/meta_B_lncRNA.csv.gz`, which is the column the
gate itself reads for that claim.

## 11. What was deliberately not touched

- **Internal audit records.** Everything under `results/revised/stage*/`,
  `docs/stage*`, `docs/review/` and `docs/decision_reports/` is preserved
  unchanged in place. The stage-14 and stage-15 freeze records still say the
  gate reported "89 of 89", which was true of those stages; the live
  documentation says 87, which is true now. The difference is traceable through
  this report and the gate's own source comment.
- **Git history.** No commit was rewritten, removed or retagged.
- **Author decisions.** AD-02 authorship, the AI-use disclosure wording and the
  code-release decision remain open and remain flagged in all three variants.
  Nothing was decided on the authors' behalf.
- **`docs/README.md`'s internal-record index**, which lists the retained process
  files under a heading stating they are not the study and should not be read as
  such. Describing those files accurately — including the word "revision" — is
  the opposite of concealment, so that section is scan-exempt by design rather
  than reworded.
