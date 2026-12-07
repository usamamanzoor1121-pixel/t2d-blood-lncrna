#!/usr/bin/env python3
"""
build_stage12_consultation.py — assemble the author consultation package.

DESIGN CONSTRAINT THAT SHAPES EVERYTHING HERE. The package has to be usable by
someone who will not open the repository. So every file in it is
self-contained: no path is given as the only way to understand a point, every
number is quoted inline, and the response template can be filled in without
looking anything up. Repository paths are present, but as corroboration rather
than as prerequisites.

WHAT IT MUST NOT DO. It must not answer anything. The response template ships
with every field blank and every option unticked, and `tests/test_stage12.py`
asserts that - a template that arrived pre-filled would be the single worst
failure mode of this stage.

Nothing is sent. The package is written to disk and that is all.

Usage:  python3 scripts/manuscript/build_stage12_consultation.py
"""
from __future__ import annotations

import pathlib
import shutil
import sys

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
S11 = ROOT / "results/revised/stage11"
S12 = ROOT / "results/revised/stage12"
PKG = S12 / "author_consultation_package"


# --------------------------------------------------------------------------
SUMMARY = """# Author decisions needed — summary

**One page. Ten decisions. None has been made for you.**

Your manuscript has been revised in response to the reviewer's fifteen
critiques. The science is finished and validated: every number in the
manuscript is re-derived from the analysis outputs by an automated check (72 of
72 pass), and 588 automated assertions across six test suites pass with no
failures.

What remains is ten decisions that **only you can make**, because they concern
your prior work, your declarations, or a journal you have not yet chosen.

## Start with these two. They are linked.

**1. Where did the twelve-gene "BIRTHS" insulin-resistance set come from?**

Your submitted manuscript calls it *"an established literature biomarker gene
set"*. Your own project summary file calls it *"the earlier, now-corrected
AD×T2D project's BIRTHS score"* — i.e. your own prior work, not external
literature. **These are different claims and we cannot tell which is right.**
If the set is in fact your own earlier score, describing it as established
literature in a published paper would misattribute your own work. This is why
it is first.

**2. What does "BIRTHS" stand for?**

It is used in the manuscript and expanded nowhere — not in either draft, not in
any script, not in any file, not in the version history. We did not guess it and
we did not look it up elsewhere, because an expansion found somewhere else
would not be evidence about what *you* meant. A second abbreviation, "BRS",
appears once in your analysis code alongside it, also undefined.

Good news: **neither decision changes any result.** The twelve genes are fully
specified in your code, the analysis ran on that list, and no gene in it reaches
statistical significance after correction under any analysis. Only the
attribution is in question.

## Then this one, because four others wait on it

**3. Which journal?** It determines the reference style, abstract length, figure
limit, required declarations and section order. Four other decisions cannot be
closed until it is made.

## Then the rest

| | Decision | What we need |
|---|---|---|
| 4 | **Author contributions** | The statement. We have not drafted it — writing it for you would be fabricated attribution. |
| 5 | **AI-use disclosure** | Confirmation. A draft is in the manuscript, marked as proposed; its content matches what actually happened. |
| 6 | **Which figures go in the main text** | Final choice. Seven figures and six tables are proposed, one per result thread; 24 figures and 10 tables would be supplementary. |
| 7 | **A novelty claim about lncRNAs** | Agreement to hedge it, or evidence for it. The Abstract says lncRNAs "have not been assessed at comparable scale"; nothing in the project substantiates that. We suggest adding "to our knowledge". |
| 8 | **Reference style and section order** | Nothing from you — it waits on the journal. |
| 9 | **Ethics statement** | Confirmation that the existing text is complete. In your submitted version it sat under the Funding heading; it now has its own. Its wording is unchanged. |
| 10 | **One unused reference** | Reference 9 (Anders & Huber 2010) is in the bibliography and cited nowhere. Remove it, or tell us where you wanted it. |

## One thing to know before you read further

The revision reports a **null result with quantified sensitivities**, not a
biomarker discovery. No gene — coding or non-coding — has a reproducible
cross-cohort signal that survives removing a single cohort. The original
positive framing cannot be restored without contradicting the analysis.

That framing is itself a decision, and it is yours. If you want a positive
framing, it needs new data: larger cohorts, measured blood-cell composition, and
validation in cohorts not used for selection.

## How to respond

Fill in `RESPONSE_TEMPLATE.md`. Every option is unticked and every field blank.
Partial answers are useful — anything you settle lets that part be finished.

Detail for each decision is in `02_evidence_briefs/`. What changes in the
manuscript once you answer is in `03_what_changes_after_decisions.md`. What we
cannot supply ourselves is in `04_information_only_authors_can_supply.md`.
"""


RESPONSE_TEMPLATE = """# Author response template

Fill in what you can and leave the rest. **Every option below is deliberately
unticked and every field deliberately blank.** Mark a choice by putting an x
between the brackets of the option you want.

Partial answers are useful: each decision can be implemented independently,
except where noted.

---

**Responding author (name and role):** ______________________________________

**Date:** ______________________

**On behalf of (all authors / self only / other):** __________________________

---

## AD-08 — Provenance of the twelve-gene insulin-resistance set

- `[ ]` **A.** It is an established set from external published literature.
  Citation (DOI or PMID is enough): ___________________________________________
- `[ ]` **B.** It is our own earlier project's score.
    - What "now-corrected" refers to: _________________________________________
    - Is that earlier work published or citable? `[ ] yes` `[ ] no`
      If yes, citation: _______________________________________________________
    - Were the twelve genes themselves drawn from published work?
      `[ ] yes` `[ ] no` `[ ] partly`
    - Is the list tested here the pre- or post-correction version?
      `[ ] pre` `[ ] post` `[ ] unsure`
- `[ ]` **C.** The provenance cannot be stated with confidence. Describe the
  twelve genes directly and make no provenance claim.
- `[ ]` Other / none of these: _______________________________________________

## AD-01 — The acronym "BIRTHS"

- `[ ]` **Retain and define it.** It stands for: _____________________________
- `[ ]` **Retain it and cite a source that defines it.** Citation: ___________
- `[ ]` **Remove it** and refer to the genes directly.
- `[ ]` **Replace it** with a plain description, e.g. "the blood
  insulin-resistance panel". Preferred phrase: ________________________________

Is "BRS" (used once in `03_report_top_hits.py`) the same set?
`[ ] yes` `[ ] no` `[ ] unsure`. If it differs, how: _________________________

## AD-07 — Target journal

- Journal: ___________________________________________________________________
- Article type, if known: ____________________________________________________
- `[ ]` Not yet decided.

## AD-02 — Author contributions

Please supply the statement, in whatever form you prefer. We have not drafted
one.

```
(your text here)
```

- `[ ]` Use CRediT taxonomy terms (requires the journal, AD-07).

## AD-03 — AI-use disclosure

The manuscript currently carries this, marked as proposed:

> "AI assistance was used for code implementation, analysis scripting,
> documentation and manuscript drafting under author direction. All scientific
> decisions, interpretation, verification of citations and final approval are
> the authors'. AI tools did not perform scientific validation and did not
> independently verify biological conclusions. Every analysis script is
> accompanied by tests with documented expected outputs."

- `[ ]` Accept as drafted.
- `[ ]` Amend — replacement text: ____________________________________________
- `[ ]` Use the journal's required form instead (needs AD-07).
- `[ ]` Remove it. *(Please note this is increasingly required rather than
  optional; we flag it rather than advise.)*

## AD-04 — Main-text figures and tables

- `[ ]` Accept the proposed selection (7 figures, 6 tables; listed in
  `02_evidence_briefs/`).
- `[ ]` Change it — what to move: ____________________________________________
- `[ ]` Defer until the journal's limits are known.

## AD-05 — The lncRNA novelty claim

The Abstract says lncRNA signal "has not been assessed at comparable scale".
Nothing in the project substantiates this.

- `[ ]` Add "to our knowledge" *(recommended; a three-word change)*.
- `[ ]` Keep it as it stands — we will supply supporting evidence:
  ____________________________________________________________________________
- `[ ]` Remove the claim.

## AD-06 — Reference style and section order

- `[ ]` Leave journal-neutral until AD-07 is settled.
- `[ ]` Format now to: _______________________________________________________

## AD-09 — Ethics statement

Current text: *"Secondary analysis of publicly available de-identified human
gene expression data from NCBI GEO (accessions in Table 1). Ethical approval and
participant consent were obtained by the original studies. No additional
institutional review was required."*

- `[ ]` Confirm this is complete and correct.
- `[ ]` Amend — replacement text: ____________________________________________

## AD-10 — Unused reference 9 (Anders & Huber 2010)

Cited nowhere in the revised manuscript. Your submitted version listed it as
"Nature Precedings. 2010"; the canonical record is *Genome Biology.
2010;11:R106, doi:10.1186/gb-2010-11-10-r106*.

- `[ ]` Remove it.
- `[ ]` Keep it, cited alongside DESeq2 as the origin of the count model, and
  upgrade to the canonical citation.
- `[ ]` Keep it — it should be cited at: _____________________________________

---

## The framing (not a numbered decision, but the most consequential item)

The revision reports a null result with quantified sensitivities. Do you accept
this framing?

- `[ ]` Yes.
- `[ ]` No / I want to discuss it. Concern: __________________________________

---

## Anything else

____________________________________________________________________________
____________________________________________________________________________
"""


WHAT_CHANGES = """# What changes in the manuscript after each decision

So you can see the cost of each answer before giving it. "Regenerated" means
rebuilt by script from the analysis outputs, not retyped.

---

## AD-08 and AD-01 — the twelve-gene set

| Option | Manuscript changes |
|---|---|
| **A** external literature | §3.11 opening sentence gains a provenance clause and a citation; one verified reference added; Conclusions may regain a provenance statement; acronym may be retained if the source defines it. |
| **B** your earlier project | §3.11 attributes the set to your prior work and states what was corrected; a reference added if the work is citable; acronym most likely dropped from the running text. |
| **C** cannot establish | §3.11 stands as it is. **No text change at all** beyond removing the author query. |

**All options:** the author-query block in §3.11 is removed, claim-audit row C20
moves from `unresolved` to resolved, and the decision register records the
answer with date and provenance.

**Nothing else moves.** No result, figure, table, or other section is affected.

## AD-07 — target journal

Nothing changes in the science. It unlocks AD-03, AD-04, AD-06 and AD-09, and
determines abstract length, reference style, figure limits, required
declarations, section order, and whether the supplementary workbook must be
split into one file per table.

## AD-02 — author contributions

One placeholder paragraph in the Statements section is replaced by your text. No
other section is touched. The automated check that currently asserts the
placeholder is present will be updated to assert the statement is non-empty
instead.

## AD-03 — AI-use disclosure

One paragraph in the Statements section; the "(Proposed; requires author
confirmation…)" marker is removed.

## AD-04 — figure and table selection

No body text changes unless an asset moves between main and supplementary, in
which case its citation moves with it. The asset inventory's `placement` column
and the submission package's figure folder are regenerated.

## AD-05 — the lncRNA novelty claim

One sentence in the Abstract. Three words if you choose the hedge.

## AD-06 — reference style and section order

Formatting only. The reference list is renumbered or restyled as a whole and the
end statements reordered. No claim changes.

## AD-09 — ethics statement

Either nothing (if you confirm the current text) or one paragraph replaced. Its
position among the end statements may move with AD-06.

## AD-10 — reference 9

Either one bibliography entry removed and 31 references renumbered, or one
in-text citation added and the entry's metadata upgraded to the verified
canonical record.

---

## Regenerated after any accepted change

- the manuscript DOCX and the reviewer-response DOCX;
- the supplementary workbook, if a table changes;
- the reference and asset audits;
- the submission package;
- the sha256 manifest;
- the numerical and consistency gates, and all six test suites, re-run.

## What will not change without new evidence and your explicit approval

Seven whole-blood cohorts and 456 samples · GSE185011 excluded from the primary
analysis · GSE184050 explicitly qualified · the nested cross-validation result
reported with its magnitude and limits · the 1.8% lncRNA common-space retention
disclosed · no FDR-significant gene claimed · GABPB1-AS1 exploratory and not
independently replicated · cell-composition confounding a major limitation ·
the neutrophil-granule enrichment not called independent replication · the
motif-based metabolic-coherence claim not restored · the null-result framing.
"""


AUTHOR_ONLY = """# Information that must come directly from the authors

Each item below was searched for in the repository and is not there. For each,
what was searched is stated, so you can see this is a gap rather than an
oversight.

---

## 1. The expansion of "BIRTHS"  *(AD-01)*

**Searched:** both manuscript drafts, every `.py`, `.R`, `.md`, `.tsv` and
`.csv` file, and every commit message in the full history. The acronym appears
in the manuscript text, in two gene-set variable names (`BIRTHS_stress`,
`BIRTHS_protect`) and in two summary files. **It is expanded nowhere.**

**Not done, deliberately:** no external search. An expansion found elsewhere
would not be evidence about what you meant by it.

## 2. The expansion of "BRS", and whether it is the same set  *(AD-01)*

**Searched:** whole repository. Exactly one occurrence —
`03_report_top_hits.py` line 11, "the BRS/BIRTHS candidate gene sets used
elsewhere in this project". Never defined.

## 3. Whether the twelve-gene set is external literature or your own prior work  *(AD-08)*

**Found, and it conflicts.** Your submitted manuscript's Conclusions call it "an
established literature biomarker gene set". Your `RESULTS_SUMMARY.md` calls it
"the earlier, now-corrected AD×T2D project's BIRTHS score" and separately refers
to "the earlier AD×T2D audit's finding for GSE221521" — which indicates an
internal analysis of this same cohort rather than an external publication.

**Not found:** any citation for the set; any per-gene literature evidence (the
project's external-literature fetch covered a different gene set — 0 of these 12
appear in it).

## 4. What "now-corrected" refers to  *(AD-08)*

**Searched:** whole repository. The phrase occurs once, with no description of
what was corrected, when, or by whom. The earlier AD×T2D project is referred to
twice and is not present in this repository.

**Why it matters:** if that score was corrected, a reader will ask whether the
list tested here is the pre- or post-correction version. Only one list exists
here and it is unversioned, so we cannot tell.

## 5. Author contributions  *(AD-02)*

**Why not derivable:** commit authorship records who committed code, not who
conceived the study, obtained funding, supervised, or approved the manuscript.
Drafting this would be fabricated attribution.

## 6. Confirmation of the AI-use disclosure  *(AD-03)*

The drafted content is accurate as a description of what happened. Whether you
wish to make that statement in your own name is yours alone.

## 7. Evidence for the lncRNA novelty claim  *(AD-05)*

**Searched:** all 32 verified references and every committed output. **No
systematic survey of prior whole-blood lncRNA meta-analyses exists in the
project.** The claim may well be true; nothing here establishes it.

## 8. Confirmation that the ethics statement is complete  *(AD-09)*

The text was carried forward from your submitted manuscript **verbatim** —
nothing added, removed or reworded. Whether it fully describes your
institutional position is a declaration only you can confirm.

## 9. Target journal  *(AD-07)*

No journal name, editor, article type or limit appears anywhere in the package.
None was invented.

## 10. Where reference 9 was meant to be cited, if anywhere  *(AD-10)*

**Searched:** every sentence of the revised manuscript. No sentence lacks a
citation that this reference would fill. It was the DESeq citation in your
submitted version and was orphaned when the revision cited DESeq2 for the
method actually run.

## 11. Affiliations

Not an open decision, but worth stating: the reviewer noted **duplicated
affiliations** in the submitted manuscript. These were **deliberately not
corrected**, because affiliations require author approval. They are carried
forward exactly as submitted.

## 12. Acceptance of the null-result framing

The most consequential item, and not something that can be verified or decided
from evidence. The framing follows from the analysis; whether you accept it is
your judgement.
"""


def main() -> None:
    if PKG.exists():
        shutil.rmtree(PKG)
    (PKG / "02_evidence_briefs").mkdir(parents=True)

    (PKG / "01_DECISION_SUMMARY.md").write_text(SUMMARY, encoding="utf-8")
    (PKG / "RESPONSE_TEMPLATE.md").write_text(RESPONSE_TEMPLATE,
                                              encoding="utf-8")
    (PKG / "03_what_changes_after_decisions.md").write_text(
        WHAT_CHANGES, encoding="utf-8")
    (PKG / "04_information_only_authors_can_supply.md").write_text(
        AUTHOR_ONLY, encoding="utf-8")

    briefs = {
        "AD-01_AD-08_priority_decisions.md":
            S12 / "stage12_priority_author_decisions.md",
        "AD-02_to_AD-10_remaining_decisions.md":
            S12 / "stage12_remaining_decision_briefs.md",
    }
    for dest, src in briefs.items():
        if not src.is_file():
            raise SystemExit(f"missing brief: {src}")
        shutil.copy2(src, PKG / "02_evidence_briefs" / dest)

    # The decision register travels with the package, as the machine-readable
    # record behind the human-readable briefs.
    reg_src = S11 / "stage11_author_decision_register.tsv"
    shutil.copy2(reg_src, PKG / "02_evidence_briefs"
                 / "decision_register.tsv")
    reg = pd.read_csv(reg_src, sep="\t", dtype=str).fillna("")

    # The asset inventory, so AD-04 can be answered without the repository.
    assets = pd.read_csv(S11 / "stage11_asset_final_audit.tsv", sep="\t")
    main_assets = assets[assets["placement_proposed"] == "main"]
    lines = ["# Proposed main-text figures and tables (decision AD-04)", "",
             "Accept, or say what to move. Every one of the 47 assets exists,",
             "is hashed, and is cited at the point listed below.", "",
             "| Label | Title | Section |", "|---|---|---|"]
    for _, r in main_assets.iterrows():
        lines.append(f"| {r.label} | {r.title} | {r.manuscript_section} |")
    supp = assets[assets["placement_proposed"] == "supplementary"]
    n_fig = int((supp["kind"] == "figure").sum())
    n_tab = int((supp["kind"] == "table").sum())
    lines += ["", f"Supplementary: {n_fig} figures and {n_tab} tables."]
    (PKG / "02_evidence_briefs" / "AD-04_proposed_main_text_assets.md"
     ).write_text("\n".join(lines) + "\n", encoding="utf-8")

    readme = f"""# Author consultation package

**Read `01_DECISION_SUMMARY.md` first.** It is one page.

Ten decisions need your input. **None has been made for you**, and the response
template ships with every option unticked.

| File | What it is |
|---|---|
| `01_DECISION_SUMMARY.md` | one page: what is needed, in priority order |
| `RESPONSE_TEMPLATE.md` | fill this in; partial answers are useful |
| `02_evidence_briefs/AD-01_AD-08_priority_decisions.md` | the two linked decisions, in full, with the evidence found and what remains unknown |
| `02_evidence_briefs/AD-02_to_AD-10_remaining_decisions.md` | the other eight |
| `02_evidence_briefs/AD-04_proposed_main_text_assets.md` | the proposed main-text figures and tables |
| `02_evidence_briefs/decision_register.tsv` | the machine-readable record, all {len(reg)} rows |
| `03_what_changes_after_decisions.md` | what each answer changes in the manuscript |
| `04_information_only_authors_can_supply.md` | what was searched for and is not in the project |

This package is **self-contained**. You do not need to open the repository or
read any code; every number quoted in it is also quoted inline where it is
used. Repository paths appear only as corroboration.

**Status: {reg.status.value_counts().to_dict()}.**

Nothing has been submitted, pushed, published or sent anywhere.
"""
    (PKG / "README.md").write_text(readme, encoding="utf-8")

    files = sorted(p for p in PKG.rglob("*") if p.is_file())
    print(f"consultation package : {PKG.relative_to(ROOT)}")
    print(f"  files              : {len(files)}")
    for p in files:
        print(f"    {p.relative_to(PKG).as_posix():<58} "
              f"{p.stat().st_size:>7,} B")
    print(f"\n  register status    : {reg.status.value_counts().to_dict()}")
    # The template must ship unanswered.
    tpl = (PKG / "RESPONSE_TEMPLATE.md").read_text(encoding="utf-8")
    assert "[x]" not in tpl.lower(), "the response template ships pre-filled"
    print("  response template  : all options unticked (asserted)")
    if not files:
        sys.exit(1)


if __name__ == "__main__":
    main()
