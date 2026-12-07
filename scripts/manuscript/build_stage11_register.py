#!/usr/bin/env python3
"""
build_stage11_register.py — the Stage 11 author decision register.

WHY A GENERATED REGISTER. The register is the one Stage 11 artefact whose whole
purpose is to NOT be answered by this stage. Generating it from explicit data
rows, with a schema check, makes two failure modes detectable: a row that
quietly acquires an answer, and a row whose status says PENDING_AUTHOR while its
resolution field has been filled in. `tests/test_stage11.py` asserts both.

Nine decisions. Seven come from `stage10_final_quality_report.md` section 6.
Two are added by Stage 11's own inspection:

  * AD-08 — the baseline calls the BIRTHS gene set "an established literature
    biomarker gene set", while the repository's own RESULTS_SUMMARY.md calls it
    "the earlier, now-corrected AD x T2D project's BIRTHS score". Those are not
    the same claim, and which one is true is an attribution only an author can
    settle. Kept separate from AD-01 (the acronym itself) on purpose: defining
    the acronym would not resolve the attribution, and vice versa.
  * AD-09 — claim C36, the ethics statement appearing under the Funding
    heading. Journal-dependent, so it cannot be settled here either.

WHAT IS RECORDED AS EVIDENCE vs WHAT NEEDS AN AUTHOR. Each row separates them.
`evidence_from_repository` holds only what was actually read out of a committed
file, with the path. `requires_from_author` holds what no file in this
repository can supply. For AD-01 that boundary matters: the gene list and the
provenance hint ARE in the repository; the expansion of the acronym is not, and
is not guessed here or looked up externally.

Usage:  python3 scripts/manuscript/build_stage11_register.py
"""
from __future__ import annotations

import pathlib

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results/revised/stage11"

PENDING = "PENDING_AUTHOR"

#: decision_id, category, issue, why_author_required, location, evidence,
#: options, recommendation, requires_from_author, consequence_if_unresolved,
#: status, resolution, resolution_provenance
DECISIONS = [
    (
        "AD-01", "terminology",
        'The acronym "BIRTHS" is used in the submitted manuscript for a '
        '"blood-insulin-resistance gene signature" and is never expanded or '
        "cited.",
        "An acronym's expansion is a fact about the authors' own prior work. It "
        "cannot be derived from this repository and must not be inferred from a "
        "plausible-sounding reading or an external search.",
        "Submitted manuscript section 3.3 (paragraph 165) and Conclusions "
        "(paragraph 209); revised manuscript section 3.11",
        "The 12-gene list IS committed: 03_report_top_hits.py lines 33-34 define "
        "BIRTHS_stress = S100A8, S100A9, TXNIP, IL1B, NLRP3, CCL2 and "
        "BIRTHS_protect = IRS1, PPARGC1A, ADIPOR1, IL10, FOXO1, TFAM. "
        "RESULTS_SUMMARY.md line 126 refers to 'the earlier, now-corrected "
        "AD x T2D project's BIRTHS score'. No expansion of the acronym appears "
        "in any committed file, in either manuscript draft, or in git history.",
        "(a) supply the expansion and a citation; (b) drop the acronym and cite "
        "the 12 genes directly, which is what the analysis actually tested; "
        "(c) drop the acronym and attribute the set to the authors' own prior "
        "project, if that is what it is",
        "Option (b) is recommended on evidence grounds alone: the committed "
        "analysis tested a 12-gene list, and that list is fully specified in "
        "the repository, so the result stands without the acronym. This is a "
        "recommendation about what the evidence supports, not a decision.",
        "The expansion of the acronym, and whether a citable publication "
        "defines it.",
        "An undefined acronym carrying a literature attribution. A reviewer or "
        "editor will query it, and it cannot be answered from the repository.",
        PENDING, "", "",
    ),
    (
        "AD-02", "authorship",
        "Author contributions are not drafted.",
        "Only the authors know who did what. A contribution statement written "
        "by anyone else is fabricated attribution.",
        "Revised manuscript, Statements section",
        "The revised manuscript carries the placeholder 'To be completed by the "
        "authors. Not drafted here, since contribution claims cannot be "
        "verified from the repository.' tests/test_stage10.py asserts that "
        "placeholder is still present, so it cannot be silently filled.",
        "(a) authors draft the statement; (b) authors supply a CRediT-format "
        "breakdown once the target journal is known",
        "",
        "The full contribution statement.",
        "Most journals reject a submission without one.",
        PENDING, "", "",
    ),
    (
        "AD-03", "declaration",
        "The AI-use disclosure is drafted but unconfirmed, and its required "
        "wording is journal-specific.",
        "A disclosure is a statement the authors make in their own name. It "
        "also depends on the target journal's policy, which is undetermined "
        "(AD-07).",
        "Revised manuscript, Statements section, marked '(Proposed; requires "
        "author confirmation and journal-specific wording.)'",
        "The drafted text states that AI assistance was used for code "
        "implementation, analysis scripting, documentation and manuscript "
        "drafting under author direction, that all scientific decisions, "
        "interpretation, citation verification and final approval are the "
        "authors', and that AI tools performed no scientific validation. Each "
        "of those statements is consistent with the repository's own record.",
        "(a) accept as drafted; (b) amend; (c) replace with the target "
        "journal's required form of words",
        "The drafted text is accurate as a description of what happened; the "
        "decision is whether the authors wish to make it in that form.",
        "Confirmation, and the journal's policy once selected.",
        "A disclosure that is inaccurate or absent is a research-integrity "
        "issue, not a formatting one.",
        PENDING, "", "",
    ),
    (
        "AD-04", "presentation",
        "Which of the 31 committed figures appear in the main text is a "
        "proposal, not a decision.",
        "Main-text figure selection is an authorial and journal-dependent "
        "choice. The evidence constrains which figures are defensible, not "
        "which are chosen.",
        "stage11_asset_final_audit.tsv, placement column",
        "7 figures and 6 tables are proposed as main-text, 24 figures and 10 "
        "tables as supplementary. Every one of the 47 assets exists and matches "
        "its recorded md5. The proposal maps one main figure to each of the "
        "seven result threads.",
        "(a) accept the proposed placement; (b) reassign; (c) defer until the "
        "journal's figure limit is known",
        "The proposed placement is internally coherent and within typical "
        "limits, but figure count limits are journal-specific (AD-07).",
        "Final selection and ordering.",
        "None immediately: the package is complete either way. Placement must "
        "be fixed before submission.",
        PENDING, "", "",
    ),
    (
        "AD-05", "claim",
        'Claim C25: lncRNAs are described as "a class of molecules that has '
        'never been tested in such numbers or in the same way in this tissue".',
        "This is a novelty claim about the published literature. No systematic "
        "search for prior whole-blood lncRNA meta-analyses was performed in "
        "this project, so the repository cannot support or refute it.",
        "Revised manuscript Discussion; claim audit row C25",
        "The claim audit records this as unresolved with the note 'no "
        "systematic search for prior lncRNA meta-analyses was performed in this "
        "project'. Stage 11 confirms no such search exists in any committed "
        "output.",
        "(a) soften to 'to our knowledge'; (b) support with a documented "
        "literature search; (c) remove the claim",
        "Option (a) is recommended: it is the weakest form that preserves the "
        "intent, and it is the only form the current evidence base licenses. "
        "The revised manuscript already avoids the strong form.",
        "Either a documented search, or a decision to soften or drop it.",
        "An unsupported novelty claim is the kind of sentence a reviewer tests "
        "with one counter-example.",
        PENDING, "", "",
    ),
    (
        "AD-06", "formatting",
        "Reference style and section order are internally consistent but not "
        "formatted to any specific journal.",
        "Depends entirely on the target journal (AD-07).",
        "Revised manuscript References; stage11_reference_final_audit.tsv",
        "32 references, numbered 1-32 with no gaps or duplicates; 31 are cited "
        "in text. References 1-14 are the authors' own, carried forward "
        "verbatim and renumbered consistently - the submitted version numbered "
        "two entries '4.' and two '5.'. References 15-29 were added by the "
        "revision and each is verified against a committed Europe PMC record. "
        "30-32 are resource citations with access dates.",
        "(a) leave journal-neutral until AD-07 is settled; (b) format now to a "
        "chosen journal's style",
        "Option (a). Reformatting before the journal is known would have to be "
        "redone.",
        "The target journal's reference style.",
        "None for author review. Required before submission.",
        PENDING, "", "",
    ),
    (
        "AD-07", "submission",
        "No target journal has been selected.",
        "Journal selection is an authorial decision. It determines abstract "
        "length, article type, reference style, figure and word limits, "
        "required declarations and supplementary-file handling.",
        "Whole submission package",
        "The package is deliberately journal-neutral. No journal name, editor, "
        "article type, word limit or formatting requirement has been invented "
        "anywhere in it.",
        "(author to select)",
        "",
        "The target journal, and its author instructions.",
        "AD-03, AD-04, AD-06 and AD-09 cannot be closed until this is settled. "
        "The package cannot be called submission-ready.",
        PENDING, "", "",
    ),
    (
        "AD-08", "attribution",
        "The submitted manuscript calls the BIRTHS gene set 'an established "
        "literature biomarker gene set'. The repository's own summary calls it "
        "the authors' earlier, since-corrected project score. These are "
        "different claims.",
        "Which characterisation is correct is a fact about the authors' prior "
        "work and its publication status. Presenting the authors' own corrected "
        "prior score as established external literature would be a "
        "misattribution; presenting established external literature as the "
        "authors' own would be the reverse.",
        "Submitted manuscript Conclusions (paragraph 209); revised manuscript "
        "section 3.11",
        "Submitted Conclusions: 'neither an established literature biomarker "
        "gene set (BIRTHS) nor a recently proposed 3-lncRNA panel ... exhibit "
        "supporting cross-cohort signal'. RESULTS_SUMMARY.md line 126: 'None of "
        "the biomarker genes used elsewhere in the field (including in the "
        "earlier, now-corrected AD x T2D project's BIRTHS score) reach FDR "
        "significance'. The revised manuscript currently says only 'the blood "
        "insulin-resistance signature genes', which avoids the misattribution "
        "but leaves the set unidentified.",
        "(a) confirm it is external published literature and supply the "
        "citation; (b) confirm it is the authors' own prior score and attribute "
        "it as such, noting the correction; (c) drop the attribution and cite "
        "the 12 genes directly",
        "Option (c) is recommended, consistent with AD-01(b): it is the only "
        "option the repository can support unaided, and the statistical result "
        "- no gene in the set reaching nominal significance - is unaffected by "
        "how the set is attributed.",
        "The publication status and correct attribution of the gene set, and "
        "what 'now-corrected' refers to.",
        "A potential misattribution in a published paper. More serious than "
        "AD-01, because an undefined acronym is a clarity problem while a wrong "
        "attribution is a correctness problem.",
        PENDING, "", "",
    ),
    (
        "AD-09", "formatting",
        "Claim C36: in the submitted manuscript the ethics statement appears "
        "under the Funding heading.",
        "The required section order and headings are journal-specific (AD-07), "
        "and the ethics statement's content is an author declaration.",
        "Submitted manuscript paragraph 213; revised manuscript Statements "
        "section",
        "baseline_manuscript_paragraphs.tsv shows the ethics text under the "
        "'Funding' section label. This may be an artefact of heading styles "
        "rather than of content. The revised manuscript gives Ethics its own "
        "heading; the content is carried forward unaltered and nothing was "
        "added to it.",
        "(a) accept the separated headings; (b) reorder to the target journal's "
        "required sequence",
        "The content was not changed, only given its own heading. No ethics "
        "claim was added, removed or reworded.",
        "Confirmation that the ethics text is complete and correct, and the "
        "journal's required section order.",
        "A misplaced or incomplete ethics statement is commonly a desk-reject.",
        PENDING, "", "",
    ),
    (
        "AD-10", "citation",
        "Reference 9 (Anders & Huber, Nature Precedings 2010) appears in the "
        "bibliography but is cited nowhere in the revised manuscript body.",
        "It is the authors' own citation. An uncited bibliography entry is a "
        "defect most journals reject, but removing someone else's citation, or "
        "attaching it to a sentence it was not chosen for, are both decisions "
        "that belong to the authors.",
        "Revised manuscript References, entry 9; "
        "stage11_reference_final_audit.tsv",
        "stage11_reference_final_audit.tsv records 31 of 32 references cited in "
        "the body; reference 9 is the exception. It was carried forward "
        "verbatim from the submitted manuscript, where it was the DESeq "
        "citation. The revision cites DESeq2 (Love et al. 2014, reference 18) "
        "for the method actually run, which is why entry 9 became orphaned.",
        "(a) remove it; (b) cite it alongside reference 18 as the "
        "negative-binomial count model's origin; (c) cite it wherever the "
        "authors originally intended",
        "Option (a) or (b). The revision cites the software actually used, so "
        "entry 9 is redundant unless the authors want the method's lineage "
        "acknowledged. It was not removed here because it is their citation.",
        "A decision to remove the entry or to place the citation.",
        "An uncited reference in the bibliography. Commonly caught at "
        "copy-editing and sometimes at desk screening.",
        PENDING, "", "",
    ),
]

COLS = ["decision_id", "category", "issue", "why_author_decision_required",
        "location", "evidence_from_repository", "options", "recommendation",
        "requires_from_author", "consequence_if_unresolved", "status",
        "resolution", "resolution_date_and_provenance"]

VALID_STATUS = {"PENDING_AUTHOR", "RESOLVED", "NOT_APPLICABLE"}


def build() -> pd.DataFrame:
    df = pd.DataFrame(DECISIONS, columns=COLS)

    # Schema and integrity checks. These are the point of generating the file.
    assert df.decision_id.is_unique, "duplicate decision id"
    assert df.status.isin(VALID_STATUS).all(), "invalid status value"
    for col in ("issue", "why_author_decision_required", "location",
                "evidence_from_repository", "requires_from_author",
                "consequence_if_unresolved"):
        blank = df.loc[df[col].str.strip() == "", "decision_id"].tolist()
        assert not blank, f"{col} is blank for {blank}"
    # A pending decision must not carry a resolution.
    pending = df[df.status == PENDING]
    leaked = pending.loc[(pending.resolution.str.strip() != "")
                         | (pending.resolution_date_and_provenance.str.strip()
                            != ""), "decision_id"].tolist()
    assert not leaked, f"pending decisions carry a resolution: {leaked}"
    return df


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    df = build()
    df.to_csv(OUT / "stage11_author_decision_register.tsv", sep="\t",
              index=False)
    print(f"decisions          : {len(df)}")
    for status, n in df.status.value_counts().items():
        print(f"  {status:16s} {n}")
    print(f"with a recommendation: "
          f"{int((df.recommendation.str.strip() != '').sum())}")
    print("\ncategories:")
    for cat, n in df.category.value_counts().items():
        print(f"  {cat:14s} {n}")
    print(f"\nwrote -> {OUT}/stage11_author_decision_register.tsv")


if __name__ == "__main__":
    main()
