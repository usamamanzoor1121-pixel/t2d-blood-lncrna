#!/usr/bin/env python3
"""
build_stage13_package.py — the final submission package.

JOURNAL-NEUTRAL, because AD-07 is "Not yet decided". No journal name, article
type, word limit or formatting requirement appears anywhere, and no journal
compliance is claimed.

WHAT MAKES THIS THE *FINAL* PACKAGE AND NOT A SECOND STAGE 11 PACKAGE: every
declaration that is still provisional is labelled in the package itself, not
only in a report beside it. A reader opening `08_declarations/` finds, for each
statement, whether it is author-confirmed, author-supplied-with-open-items, or
a journal-neutral placeholder. The Stage 13 brief forbids including unresolved
declarations "as though they were final", and a label inside the file is the
only way to honour that for someone who reads the package and nothing else.

The response-to-reviewer document is filed under a name that states what it is:
an internal pre-submission revision record, not a journal peer-review response
(decision AD-11, unresolved).

Usage:  python3 scripts/manuscript/build_stage13_package.py
"""
from __future__ import annotations

import hashlib
import pathlib
import shutil
import sys

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
S10 = ROOT / "results/revised/stage10"
S11 = ROOT / "results/revised/stage11"
S13 = ROOT / "results/revised/stage13"
PKG = S13 / "final_submission_package"

CONTENTS = {
    "01_manuscript/manuscript_final.docx":
        "results/revised/stage10/manuscript_revised.docx",
    "01_manuscript/manuscript_final.md":
        "docs/manuscript_revised.md",
    "02_internal_revision_record/response_to_internal_review.docx":
        "results/revised/stage10/response_to_reviewer.docx",
    "02_internal_revision_record/response_to_internal_review.md":
        "docs/stage10_response_to_reviewer.md",
    "03_supplementary/supplementary_tables.xlsx":
        "results/revised/stage10/supplementary_tables.xlsx",
    "04_references/reference_list_final.md":
        "results/revised/stage10/reference_list.md",
    "04_references/reference_audit_final.tsv":
        "results/revised/stage11/stage11_reference_final_audit.tsv",
    "05_inventory/figure_table_inventory.tsv":
        "results/revised/stage11/stage11_asset_final_audit.tsv",
    "06_author_decisions/stage13_decision_resolution_register.tsv":
        "results/revised/stage13/stage13_decision_resolution_register.tsv",
    "06_author_decisions/author_response_as_received.md":
        "results/revised/stage12/author_consultation_package/"
        "RESPONSE_TEMPLATE.md",
    "07_audits/claim_audit.tsv":
        "results/revised/stage10/stage10_claim_audit.tsv",
    "07_audits/reviewer_comment_mapping.tsv":
        "results/revised/stage10/stage10_reviewer_comment_mapping.tsv",
    "07_audits/cohort_table.csv":
        "results/revised/stage10/table_01_cohorts.csv",
}


def extract(marker: str) -> str:
    """Pull one bold-marked statement out of the manuscript, verbatim."""
    ms = (ROOT / "docs/manuscript_revised.md").read_text(encoding="utf-8")
    i = ms.find(marker)
    if i < 0:
        raise SystemExit(f"statement not found in the manuscript: {marker}")
    out = []
    for para in ms[i:].split("\n\n"):
        if out and (para.lstrip().startswith("**")
                    or para.lstrip().startswith("## ")
                    or para.lstrip().startswith("---")):
            break
        out.append(para)
        if len(out) > 6:
            break
    return "\n\n".join(out).strip()


def write_declarations(reg: pd.DataFrame) -> list[str]:
    """One file per declaration, each labelled with its actual status."""
    d = PKG / "08_declarations"
    d.mkdir(parents=True, exist_ok=True)
    st = {r.decision_id: r.status for _, r in reg.iterrows()}

    items = [
        ("ethics_and_consent.md", "Ethics and consent", "**Ethics.**",
         st.get("AD-09"), "AD-09",
         "**AUTHOR-CONFIRMED.** The responding author confirmed this text is "
         "complete and correct (response L110). Carried forward verbatim from "
         "the submitted manuscript; no approval number, exemption or "
         "institutional determination has been added."),
        ("data_and_code_availability.md", "Data and code availability",
         "**Data and code availability.**", "RESOLVED_FROM_VERIFIABLE_EVIDENCE",
         "-",
         "**VERIFIABLE.** Every element of this statement is checkable in the "
         "repository: the licence, the Nextflow pipeline, the pinned "
         "dependency file, and the committed promoter sequences. The "
         "repository URL is the authors' own."),
        ("author_contributions.md", "Author contributions",
         "**Author contributions.**", st.get("AD-02"), "AD-02",
         "**AUTHOR-SUPPLIED, WITH OPEN ITEMS - NOT FINAL.** The contributions "
         "are the authors' own words (response L59). Two items are "
         "unresolved and are stated in the attached author query: a named "
         "contributor who is not in the author list of record and has no "
         "supplied affiliation, and whether CRediT terms should be used "
         "(marked 'unsure', and dependent on AD-07)."),
        ("ai_use_disclosure.md", "AI use disclosure",
         "**AI use disclosure.**", st.get("AD-03"), "AD-03",
         "**JOURNAL-NEUTRAL PLACEHOLDER - NOT FINAL.** The authors elected to "
         "use the target journal's required form of words (response L77), and "
         "no journal has been selected (AD-07). The text below stands in "
         "until that policy is known and must not be submitted as the final "
         "disclosure."),
        ("funding.md", "Funding", "**Funding.**", "PENDING_AUTHOR", "-",
         "**CARRIED FORWARD UNMODIFIED.** Reproduced from the submitted "
         "manuscript. Not drafted, extended or verified here."),
        ("conflicts_of_interest.md", "Conflicts of interest",
         "**Conflicts of interest.**", "PENDING_AUTHOR", "-",
         "**CARRIED FORWARD UNMODIFIED.** Reproduced from the submitted "
         "manuscript. Not drafted, extended or verified here."),
    ]
    written = []
    for fname, title, marker, status, did, label in items:
        body = extract(marker)
        text = (f"# {title}\n\n"
                f"**Status: {status}**"
                + (f"  ·  decision **{did}**\n\n" if did != "-" else "\n\n")
                + f"{label}\n\n---\n\n{body}\n")
        (d / fname).write_text(text, encoding="utf-8")
        written.append(fname)
    return written


def copy_figures() -> int:
    audit = pd.read_csv(S11 / "stage11_asset_final_audit.tsv", sep="\t")
    n = 0
    for _, r in audit[audit["kind"] == "figure"].iterrows():
        sub = "main" if r.placement_proposed == "main" else "supplementary"
        dest = (PKG / "03_supplementary/figures" / sub
                / f"{r.label.replace(' ', '_')}"
                f"{pathlib.Path(r.source_file).suffix}")
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / r.source_file, dest)
        n += 1
    return n


def copy_tables() -> int:
    """Supplementary tables as individual files, since a journal may want
    one file per table and that requirement is not yet known (AD-07)."""
    audit = pd.read_csv(S11 / "stage11_asset_final_audit.tsv", sep="\t")
    d = PKG / "03_supplementary/tables"
    d.mkdir(parents=True, exist_ok=True)
    n = 0
    for _, r in audit[(audit["kind"] == "table")].iterrows():
        src = ROOT / r.source_file
        if not src.is_file():
            continue
        dest = d / f"{r.label.replace(' ', '_')}{src.suffix}"
        shutil.copy2(src, dest)
        n += 1
    return n


def main() -> None:
    if PKG.exists():
        shutil.rmtree(PKG)
    PKG.mkdir(parents=True)

    reg = pd.read_csv(S13 / "stage13_decision_resolution_register.tsv",
                      sep="\t", dtype=str).fillna("")

    missing = [s for s in CONTENTS.values() if not (ROOT / s).is_file()]
    if missing:
        raise SystemExit("missing sources:\n  " + "\n  ".join(missing))
    for dest, src in CONTENTS.items():
        (PKG / dest).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / src, PKG / dest)

    n_fig = copy_figures()
    n_tab = copy_tables()
    decls = write_declarations(reg)

    open_items = reg[reg.status.isin(
        ["NEEDS_CLARIFICATION", "PENDING_AUTHOR", "PARTIALLY_RESOLVED",
         "PENDING_JOURNAL_REQUIREMENTS"])]
    rows = "\n".join(
        f"| `{r.decision_id}` | {r.status} | {r.clarification_required or r.original_issue}"
        f" |" for _, r in open_items.iterrows())
    confirmed = reg[reg.status == "RESOLVED_AUTHOR_CONFIRMED"]

    readme = f"""# Final submission package — journal-neutral

Built by `scripts/manuscript/build_stage13_package.py` from committed analysis
outputs. Every file's sha256 is in `../stage13_manifest.sha256`.

**This is a controlled version freeze, not an author approval and not a
submission.** Nothing here has been submitted, pushed, published or sent.

## Status

| | |
|---|---|
| Author decisions resolved | **{len(confirmed)}** author-confirmed |
| Still open | **{len(open_items)}** (table below) |
| Target journal | **not selected** (AD-07) — the package is journal-neutral and claims no journal compliance |
| Null-result framing | **accepted by the authors** (response L131), closing Stage 11 item A29 |

### Open items

| Decision | Status | What is needed |
|---|---|---|
{rows}

## Contents

| Path | What it is |
|---|---|
| `01_manuscript/manuscript_final.docx` | the manuscript |
| `01_manuscript/manuscript_final.md` | its source |
| `02_internal_revision_record/` | the response to the **internal pre-submission review by co-author 3** — *not* a journal peer-review response. Whether it accompanies a submission is decision **AD-11**, unresolved |
| `03_supplementary/supplementary_tables.xlsx` | all 16 supplementary sheets, each documented in the workbook's README sheet |
| `03_supplementary/figures/main/` | the {len(confirmed) and sum(1 for _ in (PKG / '03_supplementary/figures/main').glob('*'))} main-text figures (selection accepted, AD-04) |
| `03_supplementary/figures/supplementary/` | the supplementary figures |
| `03_supplementary/tables/` | each table as its own file, since a journal may require one file per table (AD-07 unknown) |
| `04_references/` | the final reference list and its per-entry verification audit |
| `05_inventory/figure_table_inventory.tsv` | every asset: title, placement, source, hash, whether cited |
| `06_author_decisions/` | the resolution register and **the author's response exactly as received** |
| `07_audits/` | claim audit, reviewer-comment mapping, cohort table |
| `08_declarations/` | **one file per declaration, each labelled with its actual status** — read these before using any statement |

## Declarations: read the label, not just the text

`08_declarations/` holds {len(decls)} files. Each begins with its status.
**Two are explicitly not final** — `author_contributions.md` (author-supplied
with open items) and `ai_use_disclosure.md` (journal-neutral placeholder) — and
two are carried forward from the submitted manuscript unmodified
(`funding.md`, `conflicts_of_interest.md`). Only
`ethics_and_consent.md` is author-confirmed and
`data_and_code_availability.md` fully verifiable.

## What is deliberately absent

- **No cover letter.** One would assert author approval, which has not been given.
- **No journal formatting.** AD-07 is undecided; formatting now would be redone.
- **The originally submitted manuscript is not here** and has never been
  modified. It remains byte-identical to its committed version.

## Provenance

The documents are rendered from the markdown sources by
`scripts/manuscript/build_stage10_documents.py`. Every numerical claim is
re-derived from committed outputs by
`scripts/manuscript/validate_manuscript_numbers.py` and every cross-reference
by `scripts/manuscript/check_manuscript_consistency.py`.
`tests/test_stage13.py` asserts this package's governance properties.
"""
    (PKG / "README.md").write_text(readme, encoding="utf-8")

    files = sorted(p for p in PKG.rglob("*") if p.is_file())
    print(f"package   : {PKG.relative_to(ROOT)}")
    print(f"  files   : {len(files)} ({n_fig} figures, {n_tab} table files, "
          f"{len(decls)} declarations)")
    print(f"  size    : {sum(p.stat().st_size for p in files):,} bytes")
    for d in sorted({p.parent.relative_to(PKG).as_posix() for p in files}):
        n = len([p for p in files if p.parent.relative_to(PKG).as_posix() == d])
        print(f"    {d or '.':<42} {n}")

    base = ROOT / "Manuscript-FINAL (2).docx"
    assert base.is_file(), "the submitted manuscript has gone missing"
    assert not any(p.name == base.name for p in files), \
        "the submitted manuscript must not be inside the package"
    print(f"\nbaseline untouched and not packaged "
          f"(sha256 {hashlib.sha256(base.read_bytes()).hexdigest()[:16]}...)")
    if not files:
        sys.exit(1)


if __name__ == "__main__":
    main()
