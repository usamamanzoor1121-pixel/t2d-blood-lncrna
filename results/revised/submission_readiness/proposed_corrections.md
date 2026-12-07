# Proposed corrections

**None of these is applied.** Part 10 of this stage's brief restricts the audit
to recording defects and proposing minimal corrections, and forbids altering
the three manuscript baselines. Their hashes in
`submission_readiness_manifest.json` are unchanged from commit `2ffb466`.

Each correction below states exactly what changes, the measured effect on any
journal limit, and whether it touches scientific meaning. **None changes a
number, a threshold, an analysis or a conclusion.**

---

## C-01 — restore the "moderate stability is not replication" statement to the Scientific Reports version

**Defect:** D-01 in `reproducibility_audit.md`. Two statements present in the
canonical manuscript are absent from the Scientific Reports version, because
the 200-word abstract cap forced a rewrite and the Conclusions section was
folded away.

**File:** `docs/journal_variants/scientific_reports/overlay.md`, `## ABSTRACT`
block.

**Change (5 words):**

```
- Removing the most influential cohort multiplied discoveries tenfold.
+ Moderate stability is not replication: removing the most influential
+ cohort multiplied discoveries tenfold.
```

**Measured effect:** abstract 194 → 199 words. **Within the 200-word cap.**
Restores the canonical phrase verbatim.

**Second change**, to replace the lost Conclusions sentence — in the same
overlay's `## DISCUSSION` block, closing paragraph:

```
- These data do not establish a robust, independently replicated lncRNA
- biomarker signature for T2D in whole blood;
+ These data do not establish a robust, independently replicated lncRNA
+ biomarker signature for T2D in whole blood, and the moderately stable
+ subset — 60 protein-coding genes and one lncRNA — is not independently
+ replicated;
```

**Measured effect:** main text 4,248 → ~4,261 words. **Within the 4,500-word
cap.**

**Scientific meaning:** restores a hedge that was thinned. It weakens no claim
and strengthens none. Stage 14 treated this distinction as its CRITICAL 1
correction, which is why it is proposed rather than left.

**Author approval needed:** no — this restores canonical text. But it is not
applied here because the brief forbids baseline changes during the audit.

## C-02 — make the code-availability statements true as of today

**Defect:** §5 of `visual_manuscript_QA.md`. All three versions assert in the
present tense that the revision code is available. It is not (113 of 124 files
unpublished).

**Files:** the `## STATEMENTS` block of all three overlays.

**NARGAB** — currently *"All analysis code for the present work **is released**
under the same open-source licence in that repository"*. Two acceptable
resolutions:

- **Preferred**: publish the code first (`release_candidate/PRE_RELEASE_CHECKLIST.md`),
  after which the sentence becomes true and needs no edit.
- **If submitting before release is ever contemplated** — it should not be, at
  NARGAB, where release is a condition of publication — the sentence must
  become conditional, e.g. *"will be released under the same open-source
  licence in that repository on acceptance"*. This is **not recommended** for
  NARGAB because it does not satisfy the stated condition.

**Scientific Reports and PLOS ONE** — currently *"The code for the analyses
reported here **is available** in the same repository."* Same two options; a
Zenodo DOI is the cleaner route for PLOS, whose policy asks for a DOI or
accession.

**Scientific meaning:** none. This is a factual accuracy correction about
repository state.

**Author approval needed:** yes — it depends on the release decision (AD-07-adjacent).

## C-03 — relocate the AI-use disclosure into Methods

**Defect:** F-1 in `journal_compliance_matrix.md`. All three journals require
AI disclosure in **Methods** (NARGAB and PLOS also accept Acknowledgements;
NARGAB additionally requires it in the cover letter). Ours sits in a Statements
block.

**Change:** move the existing disclosure text into a short subsection at the
end of Methods — in the canonical numbering that is §2.9 Reproducibility,
whose subject matter it already fits — and adapt the wording to each journal's
required form.

**Measured effect:** NARGAB and PLOS ONE have no main-text limit. For
Scientific Reports, Methods are **excluded** from the 4,500-word count, so
moving text from Statements into Methods **reduces** the counted main text.
No limit is threatened.

**Scientific meaning:** none. Same text, compliant location.

**Author approval needed:** yes, but only to approve the wording — the policy
is now known for all three (see `author_decisions_consolidated.md` §3).

## C-04 — add a submission-clean build mode

**Defect:** §6 of `visual_manuscript_QA.md`. Each manuscript carries one
`AUTHOR ACTION REQUIRED` block, two `AUTHOR QUERY` blocks and three to four
`AD-xx` identifiers. These are deliberate submission guards and should stay in
the working documents — but there is **no way to produce an uploadable file
without hand-editing a generated DOCX**, which this project has avoided since
Stage 10.

**Change:** add `--submission-clean` to
`scripts/manuscript/build_journal_manuscripts.py`. It should:

1. strip the guard blocks (they are already uniformly marked as block quotes
   beginning `**[AUTHOR`);
2. **refuse to run** unless the conditions those blocks guard are satisfied —
   specifically, fail with a clear message if the code-availability statement
   still asserts availability while the release has not happened;
3. write to a distinct filename (e.g. `manuscript_<slug>_submission.docx`) so
   a clean file can never be confused with a working one.

**Scientific meaning:** none. It changes what is emitted, not what is said.

**Author approval needed:** no, but it must not be built until C-02 is
settled, since condition (2) depends on it.

## C-05 — correct the builder's main-text word count

**Defect:** D-05 in `reproducibility_audit.md`. The builder omits a separate
`### 4.1 Limitations` section from its main-text total, under-reporting NARGAB
by 274 and PLOS ONE by 274 words. No decision was affected, because only the
Scientific Reports variant has a main-text limit and it folds Limitations into
the Discussion, so its count was correct.

**Change:** in `build_journal_manuscripts.py`, include the Limitations block in
`main_words` when it is emitted as its own section.

**Scientific meaning:** none; it is a measurement fix. It would make the
enforced limits stricter, not looser, which is the right direction for a gate.

## C-06 — remove the one hard-coded absolute path

**Defect:** CR-04. See `release_candidate/path_hardcode_fix.md` for the exact
two-line change. Output bytes unchanged.

---

## Summary

| ID | Severity | Changes science? | Needs author approval? | Blocks submission? |
|---|---|---|---|---|
| C-01 | **material** — a thinned hedge | no (restores canonical text) | no | no, but should precede submission to Scientific Reports |
| C-02 | **material** — factual accuracy | no | **yes** | **yes**, for all three |
| C-03 | **material** — compliance | no | yes (wording only) | **yes**, for all three |
| C-04 | **material** — process gap | no | no | **yes** in practice: no clean file can be produced without it |
| C-05 | minor — tooling | no | no | no |
| C-06 | minor — portability | no | no | no |
