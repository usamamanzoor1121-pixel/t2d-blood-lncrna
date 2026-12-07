# Author decisions — consolidated

Source of record: `results/revised/stage13/stage13_decision_resolution_register.tsv`
(13 decisions, **6 open**, unchanged by this audit). Nothing here resolves a
decision by inference, and nothing below asks for information the repository
already holds.

**New in this audit:** three of the six open items are now *answerable from
verified journal policy* rather than genuinely unknown — AD-03 completely, and
AD-02's CRediT half and AD-07 partially. Their register status is not changed;
a transparent status note is proposed in §3 instead.

---

## 1. The six open decisions

| ID | Status | Unresolved issue | Why it matters | Affects | Evidence already held | Exact information needed | Blocks submission to |
|---|---|---|---|---|---|---|---|
| **AD-02** | PARTIALLY_RESOLVED | Author contributions were drafted from the author's own supplied text, but **Haseeb Raza is credited as a contributor and is not an author of record** (the submitted author list is Manzoor, Khalid, Medvedeva) and no affiliation was supplied. CRediT mapping also unsettled | Authorship cannot be changed after submission without a formal process at any of the three journals. All three require a contributions statement; PLOS requires CRediT roles **in the submission form** | Statements (Author contributions), all three variants | the author's verbatim contribution text; the submitted author list; the AUTHOR QUERY block already embedded in all three manuscripts | (a) Is Haseeb Raza an author or an acknowledgee? (b) If an author, his affiliation. (c) Confirmation of the final phrasing. (d) CRediT roles per person — **the taxonomy is now known for all three journals, so this is answerable now** | **ALL THREE** |
| **AD-03** | PENDING_JOURNAL_REQUIREMENTS | AI-use disclosure wording is journal-specific and was left as a labelled journal-neutral placeholder pending AD-07 | Every one of the three journals **requires** AI disclosure, and all three require it **in Methods** (not in a Statements block, where ours currently sits) | Statements (AI use disclosure) → must move to Methods, all three variants | the drafted disclosure text; and now the verified policy for all three journals (`journal_compliance_matrix.md` items 11) | **Nothing further from the author on policy** — only confirmation that the drafted wording may be adapted to each journal's required form and relocated into Methods. NARGAB additionally requires it in the cover letter | **ALL THREE**, but now resolvable without new author input |
| **AD-07** | PENDING_AUTHOR | No target journal selected; explicitly deferred by the author | Determines word limits, reference style, figure format, supplementary packaging, AI-disclosure wording and the CRediT requirement. Also determines the APC and which waiver window applies | whole package | the completed journal assessment (`manuscript_reconstruction/journal_selection/`) and this audit's revised ranking (`final_journal_recommendation.md`) | **A decision between NARGAB, Scientific Reports and PLOS ONE** — informed by the finding that NARGAB's code-release condition is currently unmet | — (it *is* the gating decision) |
| **AD-08** | NEEDS_CLARIFICATION | The submitted manuscript calls the twelve-gene set "an established literature biomarker gene set"; `RESULTS_SUMMARY.md` calls it the authors' earlier, now-corrected AD × T2D project score. The author's reply, "leave it.", admits at least three readings and no option box was ticked | §3.11 currently makes **no provenance claim**, which is safe but leaves a known conflict between two project documents unexplained. A reviewer who finds both will ask | §3.11, all three variants | both conflicting descriptions; the Stage 11 query and the author's verbatim reply | Which of options A, B or C is intended. If B, what "now-corrected" refers to, and whether the list tested here is the pre- or post-correction version | none — **not a blocker**; the current text is defensible as written |
| **AD-11** | NEEDS_CLARIFICATION | Whether the response-to-review document belongs in a journal submission package, given that a first submission has no prior review to respond to. The document is correctly labelled an internal pre-submission review by co-author 3 | Including it could confuse an editor into thinking this is a resubmission; excluding it loses useful context | `02_internal_revision_record/` in each package — **not the manuscript text** | the corrected header stating what the review was | Whether to include the document, exclude it, or adapt it into a cover letter | none for the manuscript; affects **package assembly only** |
| **BRS** | NEEDS_CLARIFICATION | "BRS" appears once, in `03_report_top_hits.py` line 11, as "the BRS/BIRTHS candidate gene sets". No expansion exists anywhere | Nothing in any manuscript uses it. It matters only if the code is released, because a released script would carry an undefined abbreviation | **no manuscript text** — historical analysis script only | the single occurrence; confirmation that no expansion is recorded | What BRS stands for, and whether it denotes the same set as BIRTHS | none for the manuscript. **Becomes cosmetically relevant at code release** |

## 2. Blocking summary

| Decision | NARGAB | Scientific Reports | PLOS ONE |
|---|---|---|---|
| AD-02 authorship | blocks | blocks | blocks (CRediT required in the form) |
| AD-03 AI disclosure | blocks | blocks | blocks |
| AD-07 journal choice | gating | gating | gating |
| AD-08 panel provenance | no | no | no |
| AD-11 response document | package only | package only | package only |
| BRS | no (code-release cosmetic) | no | no |

**Two decisions genuinely block all three journals: AD-02 and AD-03.** AD-03
no longer needs new information from the author — only approval to adapt and
relocate existing text. AD-02 needs a real answer that only the authors can
give.

## 3. Proposed transparent status corrections

Per the brief, where an item is not actually unresolved the evidence is
documented and a status correction proposed **without changing the decision
history**. None of these is applied; the register is untouched.

| ID | Current status | Proposed status | Evidence |
|---|---|---|---|
| AD-03 | PENDING_JOURNAL_REQUIREMENTS | **READY_FOR_AUTHOR_APPROVAL** | The dependency was "the target journal's AI-disclosure policy". That policy is now retrieved and recorded for **all three** candidate journals, so the item no longer waits on journal information — it waits only on the author's approval to adapt the wording and move it into Methods |
| AD-02 (CRediT half only) | PARTIALLY_RESOLVED | unchanged, but the CRediT sub-dependency is **discharged** | The sub-dependency was "CRediT mapping once AD-07 is settled". CRediT applicability is now known for all three (PLOS requires it in the form; the other two require a contributions statement), so CRediT roles can be drafted now for whichever journal is chosen. The authorship question itself remains genuinely open |
| BRS | NEEDS_CLARIFICATION | unchanged | Correctly open. Worth noting it is **not** a manuscript blocker and affects only a historical script, which this audit confirms is unmodified |

## 4. What this audit did *not* do

- It did not resolve any decision by inference.
- It did not alter the register.
- It did not draft a funding statement, a competing-interests declaration, an
  ethics exemption, an author contribution or an AI-use statement that the
  authors had not already supplied. Funding and competing interests remain
  "*(Unchanged from the submitted manuscript.)*" in all three variants, which
  all three journals will require to be replaced with positive statements —
  that is author information, listed in `journal_compliance_matrix.md` F-3,
  not something this audit may supply.
