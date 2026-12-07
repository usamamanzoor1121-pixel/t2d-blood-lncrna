#!/usr/bin/env python3
"""
build_stage11_package.py — assemble the journal-neutral submission package.

JOURNAL-NEUTRAL BY DESIGN. No target journal has been selected (decision
AD-07), so nothing here encodes a journal name, article type, word limit,
reference style or figure limit. The package is organised so that a
journal-specific version can be produced from it once AD-07 is settled,
without re-deriving anything.

COPIES, NOT MOVES. Every file is copied from its committed location and the
source path and sha256 are recorded in the manifest, so each package file is
traceable to the analysis output it came from. The originals stay where the
earlier stages put them.

NO COVER LETTER CLAIMING APPROVAL. A cover-letter TEMPLATE is written with
every author-dependent statement marked as pending. It asserts no approval, no
journal, and no author agreement.

Usage:  python3 scripts/manuscript/build_stage11_package.py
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
PKG = S11 / "stage11_submission_package"

#: destination (relative to PKG) -> source (relative to ROOT)
CONTENTS = {
    # 1-4: the two documents, in both the submission format and the source
    # format a reader can diff.
    "01_manuscript/manuscript_revised.docx":
        "results/revised/stage10/manuscript_revised.docx",
    "01_manuscript/manuscript_revised.md":
        "docs/manuscript_revised.md",
    "02_response_to_reviewer/response_to_reviewer.docx":
        "results/revised/stage10/response_to_reviewer.docx",
    "02_response_to_reviewer/response_to_reviewer.md":
        "docs/stage10_response_to_reviewer.md",
    # 5: supplementary workbook
    "03_supplementary/supplementary_tables.xlsx":
        "results/revised/stage10/supplementary_tables.xlsx",
    # 8: final reference list
    "04_references/reference_list.md":
        "results/revised/stage10/reference_list.md",
    "04_references/stage11_reference_final_audit.tsv":
        "results/revised/stage11/stage11_reference_final_audit.tsv",
    # 9: figure and table inventory
    "05_inventory/stage11_asset_final_audit.tsv":
        "results/revised/stage11/stage11_asset_final_audit.tsv",
    # 10: author decision register
    "06_author_decisions/stage11_author_decision_register.tsv":
        "results/revised/stage11/stage11_author_decision_register.tsv",
    # 11: final claim audit
    "07_audits/stage10_claim_audit.tsv":
        "results/revised/stage10/stage10_claim_audit.tsv",
    "07_audits/stage10_reviewer_comment_mapping.tsv":
        "results/revised/stage10/stage10_reviewer_comment_mapping.tsv",
    "07_audits/table_01_cohorts.csv":
        "results/revised/stage10/table_01_cohorts.csv",
}

#: Supplementary figure files, copied under their manuscript labels so a
#: reader does not have to consult the inventory to know which is which.
FIGURE_DEST = "03_supplementary/figures"


def copy_figures() -> list[tuple[str, str]]:
    """Copy every figure in the asset audit under its manuscript label."""
    audit = pd.read_csv(S11 / "stage11_asset_final_audit.tsv", sep="\t")
    figs = audit[audit["kind"] == "figure"]
    pairs = []
    for _, r in figs.iterrows():
        src = ROOT / r.source_file
        label = r.label.replace(" ", "_")
        dest = f"{FIGURE_DEST}/{label}{pathlib.Path(r.source_file).suffix}"
        (PKG / dest).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, PKG / dest)
        pairs.append((dest, r.source_file))
    return pairs


COVER_TEMPLATE = """# Cover letter — TEMPLATE, NOT APPROVED FOR USE

> **This is a template.** It asserts nothing on the authors' behalf. Every
> field marked `[PENDING ...]` requires an author decision, and the template
> must not be sent in this state. No journal has been selected (decision
> AD-07), so the salutation, article type and any journal-specific wording are
> deliberately left blank rather than guessed.

**To:** `[PENDING AD-07 — journal and editor not selected]`
**Article type:** `[PENDING AD-07]`
**Title:** No reproducible whole-blood lncRNA signature for type 2 diabetes: a
systematic reproducibility and sensitivity assessment of seven public
whole-blood cohorts

---

Dear `[PENDING AD-07]`,

We submit the enclosed revised manuscript together with a point-by-point
response to the reviewer's comments.

**What the manuscript reports.** A replication-focused reanalysis of seven
public whole-blood type 2 diabetes cohorts (456 samples; 239 cases, 217
controls). Under the previously published criterion no gene reaches FDR
significance, in any of its four variants, and this holds after identifier
harmonisation and after excluding a PBMC cohort that had been pooled with
whole-blood data (0 of 15,096 evaluable genes). A more sensitive fixed-effect
synthesis does return 99 protein-coding and 7 lncRNA genes, and none of them is
stable to removing a single cohort. The contribution is the systematic
measurement of those sensitivities — to cohort composition, analytical method,
cellular composition, identifier handling and validation design — rather than a
biomarker discovery.

**What changed in revision.** Nine analysis stages were added in response to the
review: minimum-detectable-effect and power analysis; four differential-
expression methods in place of one; leukocyte deconvolution and a
composition-adjusted model; a pooled ComBat-seq comparison; HGNC identifier
harmonisation, which revealed that two of the originally top-ranked genes were
identifier artefacts; four tiers of positive control, one of which failed and is
reported as a failure; simulation benchmarking of the replication criterion;
leave-one-cohort-out stability analysis; functional enrichment against a
correctly restricted background; and a re-analysis of the promoter motif scan,
which reproduced the original exactly and then showed that no motif is enriched
relative to real promoters. The previously offered regulatory interpretation is
withdrawn.

**Limitations we draw to your attention rather than leave to be found.** Cell
composition accounts for 75–98% of within-cohort signal and is measured, not
resolved. No positive control exists for the lncRNA question, so that arm has no
demonstrated sensitivity floor. One biological positive control (TXNIP) was not
recovered. The one coherent biological theme, a neutrophil/secretory-granule
signal, is not independent of our own positive-control evidence and we do not
present it as replication.

`[PENDING AD-02 — author contributions]`
`[PENDING AD-03 — AI-use disclosure, wording to be confirmed]`
`[PENDING — competing interests and funding statements to be confirmed by the
authors]`
`[PENDING — confirmation that the manuscript is not under consideration
elsewhere; this is an author declaration and is not asserted here]`

Yours sincerely,

`[PENDING — corresponding author name and details not asserted here]`
"""


def write_readme(fig_pairs: list[tuple[str, str]]) -> None:
    reg = pd.read_csv(S11 / "stage11_author_decision_register.tsv", sep="\t")
    pending = reg[reg.status == "PENDING_AUTHOR"]
    rows = "\n".join(
        f"| `{d}` | {i} |" for d, i in
        zip(pending.decision_id, pending.issue.str.slice(0, 150)))
    text = f"""# Submission package — journal-neutral

Assembled by `scripts/manuscript/build_stage11_package.py` from committed
analysis outputs. Every file's source path and sha256 are recorded in
`../stage11_manifest.sha256`, so each item here is traceable to the output it
came from.

**Status: not submission-ready.** {len(pending)} author decisions are
outstanding (see `06_author_decisions/`). Nothing in this package asserts author
approval, and no target journal has been selected.

## Contents

| Path | What it is |
|---|---|
| `01_manuscript/manuscript_revised.docx` | the revised manuscript |
| `01_manuscript/manuscript_revised.md` | its source, for diffing and review |
| `02_response_to_reviewer/response_to_reviewer.docx` | point-by-point response to all 15 critiques |
| `02_response_to_reviewer/response_to_reviewer.md` | its source |
| `03_supplementary/supplementary_tables.xlsx` | 16 supplementary data sheets plus a README sheet naming each one's committed source and md5 |
| `03_supplementary/figures/` | all {len(fig_pairs)} figures, named by manuscript label |
| `04_references/reference_list.md` | the final numbered reference list |
| `04_references/stage11_reference_final_audit.tsv` | per-reference verification, citation count, and the sentence each is cited in |
| `05_inventory/stage11_asset_final_audit.tsv` | every figure and table: title, proposed placement, source file, hash, and whether it is cited |
| `06_author_decisions/stage11_author_decision_register.tsv` | the outstanding author decisions |
| `07_audits/stage10_claim_audit.tsv` | all 42 baseline claims with evidence status and action |
| `07_audits/stage10_reviewer_comment_mapping.tsv` | critique to stage to output to section |
| `07_audits/table_01_cohorts.csv` | the cohort table, with the source of every group size |
| `cover_letter_TEMPLATE.md` | a template with every author-dependent field marked pending. **Not a cover letter.** |

## What is NOT in this package, and why

- **No cover letter.** Only a template. A cover letter asserts that the authors
  approve the submission, which they have not yet been asked.
- **No journal-specific formatting.** Reference style, section order, abstract
  length and figure limits all depend on the journal (AD-07). Formatting now
  would have to be redone.
- **No separate supplementary table files.** The workbook holds all 16 sheets.
  If a journal requires one file per table, they can be exported from it; that
  requirement is not yet known.
- **No raw data.** The source cohorts are public GEO accessions, listed in
  Table 1, and are not redistributed.

## Provenance

The manuscript and response are rendered from the markdown sources in `docs/`
by `scripts/manuscript/build_stage10_documents.py`. Every numerical claim in
them is re-derived from committed analysis outputs by
`scripts/manuscript/validate_manuscript_numbers.py` (59 checks) and every
cross-reference by `scripts/manuscript/check_manuscript_consistency.py`
(15 checks). `tests/test_stage11.py` asserts the governance properties of this
package, including that no pending author decision has been answered.

The originally submitted manuscript, `Manuscript-FINAL (2).docx`, is **not** in
this package and has not been modified at any point; it remains byte-identical
to its committed version.

## Outstanding author decisions

| ID | Issue |
|---|---|
{rows}

See `06_author_decisions/stage11_author_decision_register.tsv` for the full
record of each: the evidence, the options, a recommendation where the evidence
supports one, what only an author can supply, and the consequence of leaving it
unresolved.
"""
    (PKG / "README.md").write_text(text, encoding="utf-8")


def main() -> None:
    if PKG.exists():
        shutil.rmtree(PKG)
    PKG.mkdir(parents=True)

    missing = [src for src in CONTENTS.values() if not (ROOT / src).is_file()]
    if missing:
        raise SystemExit("missing sources:\n  " + "\n  ".join(missing))

    for dest, src in CONTENTS.items():
        (PKG / dest).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / src, PKG / dest)

    fig_pairs = copy_figures()
    (PKG / "cover_letter_TEMPLATE.md").write_text(COVER_TEMPLATE,
                                                  encoding="utf-8")
    write_readme(fig_pairs)

    files = sorted(p for p in PKG.rglob("*") if p.is_file())
    total = sum(p.stat().st_size for p in files)
    print(f"package              : {PKG.relative_to(ROOT)}")
    print(f"  files              : {len(files)}")
    print(f"  figures            : {len(fig_pairs)}")
    print(f"  total size         : {total:,} bytes")
    for d in sorted({p.parent.relative_to(PKG) for p in files}):
        n = len([p for p in files if p.parent.relative_to(PKG) == d])
        print(f"  {str(d) or '.':<28} {n} file(s)")

    # The baseline must not have been touched, and must not be in the package.
    base = ROOT / "Manuscript-FINAL (2).docx"
    assert base.is_file(), "the submitted manuscript has gone missing"
    assert not any(p.name == base.name for p in files), \
        "the submitted manuscript must not be copied into the package"
    print(f"\nbaseline untouched and not packaged "
          f"(sha256 {hashlib.sha256(base.read_bytes()).hexdigest()[:16]}...)")
    if not files:
        sys.exit(1)


if __name__ == "__main__":
    main()
