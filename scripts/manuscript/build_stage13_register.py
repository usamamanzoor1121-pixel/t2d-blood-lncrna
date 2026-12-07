#!/usr/bin/env python3
"""
build_stage13_register.py — the decision resolution register.

Records what the author actually answered, verbatim, and what was done about
it. The Stage 11 and Stage 12 registers are preserved untouched; this is a
third register, not a replacement.

THE INVARIANTS THIS FILE ENFORCES, because they are the ones that matter when
an answer has arrived and the temptation to tidy is highest:

  * every row carries the author's words verbatim, or an explicit statement
    that the field was blank - never a paraphrase standing in for a quote;
  * a row may only be RESOLVED_AUTHOR_CONFIRMED if an option was actually
    selected. A blank answer cannot become a resolution, and neither can a
    recommendation of ours;
  * a NEEDS_CLARIFICATION row must say what clarification is needed and must
    authorise no content change;
  * a row that authorises a manuscript change must name the affected sections.

`tests/test_stage13.py` asserts the same things independently.

Usage:  python3 scripts/manuscript/build_stage13_register.py
"""
from __future__ import annotations

import pathlib

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
S13 = ROOT / "results/revised/stage13"
RESPONSE = (ROOT / "results/revised/stage12/author_consultation_package"
            / "RESPONSE_TEMPLATE.md")

CONFIRMED = "RESOLVED_AUTHOR_CONFIRMED"
EVIDENCE = "RESOLVED_FROM_VERIFIABLE_EVIDENCE"
PARTIAL = "PARTIALLY_RESOLVED"
CLARIFY = "NEEDS_CLARIFICATION"
PENDING = "PENDING_AUTHOR"
JOURNAL = "PENDING_JOURNAL_REQUIREMENTS"

VALID = {CONFIRMED, EVIDENCE, PARTIAL, CLARIFY, PENDING, JOURNAL}

ROWS = [
    (
        "AD-01",
        'The acronym "BIRTHS" is used in the submitted manuscript and expanded '
        "nowhere in the repository.",
        '[yes ] **Remove it** and refer to the genes directly. / '
        '[yes ] **Replace it** with a plain description, e.g. "the blood '
        'insulin-resistance panel". Preferred phrase: (left blank)',
        "Remove the acronym; use a plain description",
        "Both marked options point the same way, so the direction is "
        "unambiguous. The manuscript's existing wording, 'Twelve blood "
        "insulin-resistance signature genes were tested', already contains no "
        "acronym and is already a plain description.",
        "Acronym removal confirmed and already satisfied by the existing "
        "wording. The example phrase in the option text was NOT adopted as "
        "though the author had written it; the Preferred phrase field is "
        "blank. One BIRTHS occurrence remains inside the AD-08 author query, "
        "where it is needed to pose that question.",
        "none - the existing wording already satisfies the decision",
        "3.11",
        CONFIRMED,
        "RESPONSE_TEMPLATE.md L40-L42, sha256 a7ff8722...",
        "",
    ),
    (
        "AD-02",
        "Author contributions were not drafted.",
        "(Usama designed the pipeline, Ayesha contributed in making the "
        "manuscripting, Haseeb raza and Usama contributed in scripts writing, "
        "Dr yulia supervised the whole research) / [ unsure] Use CRediT "
        "taxonomy terms (requires the journal, AD-07).",
        "Prose statement supplied; CRediT marked unsure",
        "Submitted author list is Usama Manzoor, Ayesha Khalid, Yulia A. "
        "Medvedeva (baseline_manuscript_text.md para 1). 'Haseeb raza' is NOT "
        "in it and appears nowhere else in the repository.",
        "Statement integrated using only the supplied contributions, with "
        "names completed from the submitted author list. Haseeb Raza is named "
        "as the author wrote him and flagged: he is not an author of record "
        "and no affiliation was supplied, so whether to add him as an author "
        "or acknowledge him is NOT decided here. CRediT not applied.",
        "add the contributions statement and its author query",
        "Statements (Author contributions)",
        PARTIAL,
        "RESPONSE_TEMPLATE.md L59, L62",
        "Whether Haseeb Raza should be added as an author or named in the "
        "Acknowledgements, and his affiliation; confirmation of the final "
        "phrasing; CRediT mapping once AD-07 is settled.",
    ),
    (
        "AD-03",
        "The AI-use disclosure was drafted but unconfirmed, and its required "
        "wording is journal-specific.",
        "[yes ] Use the journal's required form instead (needs AD-07).",
        "Use the journal's required form",
        "AD-07 is 'Not yet decided', so no journal policy is knowable. No "
        "journal's wording is claimed anywhere.",
        "The drafted text is retained as an explicitly labelled "
        "journal-neutral placeholder that names AD-07 as the decision it "
        "awaits and states it is not the final disclosure.",
        "re-label the disclosure to reflect the choice actually made",
        "Statements (AI use disclosure)",
        JOURNAL,
        "RESPONSE_TEMPLATE.md L77, read together with L51",
        "The target journal's AI-disclosure policy, once AD-07 is settled.",
    ),
    (
        "AD-04",
        "Main-text figure and table selection was a proposal, not a decision.",
        "[ yes] Accept the proposed selection (7 figures, 6 tables).",
        "Accept as proposed",
        "stage11_asset_final_audit.tsv: 13 main-text assets, all present, all "
        "md5s unchanged since Stage 10, all cited in the body; 24 "
        "supplementary figures and 10 supplementary tables distinguished.",
        "Selection accepted. Verified that every selected asset exists, is "
        "cited, and matches the claim it supports; no obsolete asset is "
        "included.",
        "none - the proposal is already implemented",
        "throughout Results; asset inventory",
        CONFIRMED,
        "RESPONSE_TEMPLATE.md L83",
        "",
    ),
    (
        "AD-05",
        'The Abstract claimed lncRNA signal "has not been assessed at '
        'comparable scale", which no committed output substantiates.',
        '[yes ] Add "to our knowledge" (recommended; a three-word change).',
        'Add "to our knowledge"',
        "No literature search exists in any committed output; the reference "
        "audit's 32 entries contain no systematic survey of prior whole-blood "
        "lncRNA meta-analyses.",
        'Hedge added. The absolute "never been tested" form was already '
        "removed in Stage 10 and is NOT restored.",
        "add the three-word hedge",
        "Abstract (Background)",
        CONFIRMED,
        "RESPONSE_TEMPLATE.md L93",
        "",
    ),
    (
        "AD-06",
        "Reference style and section order were internally consistent but not "
        "formatted to any journal.",
        "[yes ] Leave journal-neutral until AD-07 is settled.",
        "Stay journal-neutral",
        "32 references numbered 1-32, no gaps or duplicates, all cited; the "
        "submitted manuscript's duplicate '4.' and '5.' numbering is fixed.",
        "Decision itself is settled: remain journal-neutral. The formatting "
        "work remains blocked on AD-07 as a consequence, not as an open "
        "question.",
        "none",
        "References; Statements order",
        CONFIRMED,
        "RESPONSE_TEMPLATE.md L100",
        "",
    ),
    (
        "AD-07",
        "No target journal had been selected.",
        "[yes ] Not yet decided. (Journal and Article type fields left blank)",
        "Not yet decided",
        "No journal name, editor, article type or limit appears anywhere in "
        "the package; none was invented.",
        "Explicitly deferred by the author. The package remains "
        "journal-neutral and no journal compliance is claimed.",
        "none",
        "whole package",
        PENDING,
        "RESPONSE_TEMPLATE.md L51",
        "The target journal and article type.",
    ),
    (
        "AD-08",
        "The submitted manuscript calls the twelve-gene set 'an established "
        "literature biomarker gene set'; RESULTS_SUMMARY.md calls it the "
        "authors' earlier, now-corrected AD x T2D project's score.",
        "Options A, B and C all left unticked. Free text on the Other line, "
        "whose checkbox is also unticked: 'leave it.'",
        "none selected",
        "Stage 12's evidence stands: the 12-gene list is committed; "
        "RESULTS_SUMMARY.md attributes the score to the earlier project "
        "twice; no expansion or citation exists; Stage 8's literature fetch "
        "covers 0 of the 12 genes.",
        "NOT RESOLVED. 'leave it.' admits at least three readings that lead "
        "to different manuscripts - leave the current text (no provenance "
        "claim), leave the decision for later, or leave the submitted "
        "manuscript's attribution (which the evidence contradicts). No option "
        "box was ticked. The Stage 11 author query is retained verbatim and "
        "no provenance claim is published.",
        "none - the author query is retained unchanged",
        "3.11",
        CLARIFY,
        "RESPONSE_TEMPLATE.md L34",
        "Which of options A, B or C is intended. If B, what 'now-corrected' "
        "refers to and whether the list tested here is the pre- or "
        "post-correction version.",
    ),
    (
        "AD-09",
        "In the submitted manuscript the ethics statement sat under the "
        "Funding heading.",
        "[ yes] Confirm this is complete and correct.",
        "Confirm as it stands",
        "The text was carried forward verbatim in Stage 11; nothing was "
        "added, removed or reworded, and no approval number, exemption or "
        "institutional determination was invented.",
        "Confirmed by the author. No change made. It retains its own heading; "
        "its position among the end statements still follows AD-06/AD-07.",
        "none",
        "Statements (Ethics)",
        CONFIRMED,
        "RESPONSE_TEMPLATE.md L110",
        "",
    ),
    (
        "AD-10",
        "Reference 9 was in the bibliography and cited nowhere.",
        "[yes ] Keep it, cited alongside DESeq2 as the origin of the count "
        "model, and upgrade to the canonical citation.",
        "Keep, cite beside DESeq2, upgrade metadata",
        "Canonical record verified in Stage 12 and cached: Genome Biology "
        "2010;11:R106, doi:10.1186/gb-2010-11-10-r106, PMID 20979621.",
        "Implemented. Cited in Methods 2.2 as '[9,18]' with the relationship "
        "stated, and the bibliography entry upgraded from 'Nature "
        "Precedings. 2010'. The reference audit now reports 32 of 32 cited; "
        "no orphan reference remains.",
        "add the in-text citation and upgrade the bibliography entry",
        "2.2 Differential expression; References",
        CONFIRMED,
        "RESPONSE_TEMPLATE.md L120-L121; "
        "stage12/reference_cache/europepmc_anders_huber_2010.json",
        "",
    ),
    (
        "AD-11",
        "NEW, raised by this stage. The review answered was an internal "
        "pre-submission review by co-author 3, but the response document did "
        "not say so and could be read as a response to journal peer review.",
        "(not put to the author - raised after the response was received)",
        "n/a",
        "docs/review/medvedeva_review_2026-11.md header states Dr Medvedeva "
        "is co-author 3 and that this is an internal pre-submission revision "
        "cycle, not journal peer review. Confirmed against the submitted "
        "author list.",
        "An accuracy correction was made: one sourced sentence added to the "
        "response document's header stating what the review was. Whether the "
        "document belongs in a journal submission package is NOT decided; it "
        "is labelled an internal revision record in the final package.",
        "add the sourced disclosure sentence to the response header",
        "Response to reviewer (header)",
        CLARIFY,
        "raised in Stage 13 from committed evidence",
        "Whether the response document should accompany a journal submission, "
        "given that a first submission has no prior review to respond to.",
    ),
    (
        "BRS",
        "A second undefined abbreviation, used once in 03_report_top_hits.py "
        "line 11 as 'the BRS/BIRTHS candidate gene sets'.",
        "[ yes] unsure (to: is BRS the same set?). 'If it differs, how:' left "
        "blank.",
        "unsure",
        "BRS appears exactly once in the repository, in a module docstring. "
        "It appears in NO manuscript, response, table or figure.",
        "NOT RESOLVED, and no action possible or needed. No expansion was "
        "invented. The historical analysis script is left unmodified.",
        "none",
        "none - the abbreviation is not in any manuscript text",
        CLARIFY,
        "RESPONSE_TEMPLATE.md L45",
        "What BRS stands for and whether it denotes the same gene set as "
        "BIRTHS.",
    ),
    (
        "FRAMING",
        "Stage 11 sign-off item A29: whether the authors accept the "
        "null-result framing. The single most consequential open item.",
        "[yes ] Yes.",
        "Accept the null-result framing",
        "The framing follows from the committed analysis: no gene, coding or "
        "non-coding, has a reproducible cross-cohort signal that survives "
        "removing a single cohort.",
        "ACCEPTED by the author on behalf of all authors. Stage 11 sign-off "
        "item A29 is closed.",
        "none - the framing already stands",
        "Title; Abstract; Discussion; Conclusions",
        CONFIRMED,
        "RESPONSE_TEMPLATE.md L131",
        "",
    ),
]

COLS = ["decision_id", "original_issue", "author_response_verbatim",
        "selected_option", "evidence_checked", "resolution",
        "manuscript_changes_authorised", "affected_sections", "status",
        "provenance", "clarification_required"]


def build() -> pd.DataFrame:
    df = pd.DataFrame(ROWS, columns=COLS)

    assert df.decision_id.is_unique, "duplicate decision id"
    assert df.status.isin(VALID).all(), (
        f"invalid status: {sorted(set(df.status) - VALID)}")

    for _, r in df.iterrows():
        did = r.decision_id
        assert str(r.author_response_verbatim).strip(), (
            f"{did}: author_response_verbatim is empty")
        if r.status == CONFIRMED:
            assert str(r.selected_option).strip() not in ("", "none selected",
                                                          "n/a"), (
                f"{did}: marked {CONFIRMED} without a selected option")
        if r.status == CLARIFY:
            assert str(r.clarification_required).strip(), (
                f"{did}: {CLARIFY} without stating what is needed")
            assert str(r.manuscript_changes_authorised).startswith(
                ("none", "NOT RESOLVED", "An accuracy correction",
                 "add the sourced")), (
                f"{did}: {CLARIFY} must not authorise a content change")
        if not str(r.manuscript_changes_authorised).startswith("none"):
            assert str(r.affected_sections).strip() and \
                not str(r.affected_sections).startswith("none"), (
                f"{did}: authorises a change but names no section")
        assert str(r.provenance).strip(), f"{did}: no provenance"
    return df


def main() -> None:
    S13.mkdir(parents=True, exist_ok=True)
    assert RESPONSE.is_file(), f"author response not found: {RESPONSE}"
    df = build()
    df.to_csv(S13 / "stage13_decision_resolution_register.tsv", sep="\t",
              index=False)

    print(f"decisions recorded : {len(df)}")
    for st, n in df.status.value_counts().items():
        print(f"  {st:35s} {n}")
    n_changed = int((~df.manuscript_changes_authorised.str.startswith("none"))
                    .sum())
    print(f"\nrows authorising a manuscript change : {n_changed}")
    print(f"rows needing clarification           : "
          f"{int((df.status == CLARIFY).sum())}")
    for _, r in df[df.status == CLARIFY].iterrows():
        print(f"  {r.decision_id}: {r.clarification_required[:70]}")
    print(f"\nwrote -> {S13.name}/stage13_decision_resolution_register.tsv")


if __name__ == "__main__":
    main()
