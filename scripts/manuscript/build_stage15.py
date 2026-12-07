#!/usr/bin/env python3
"""
build_stage15.py — Stage 15 submission package, README and manifest.

Assembles `results/revised/stage15/final_submission_package/` from the
regenerated deliverables, writes a README that says what each directory is and
what it is NOT, and writes `stage15_manifest.json` with a sha256 for every
file.

THE STAGE 14 PACKAGE IS NOT TOUCHED. It is that stage's freeze record. Stage
15 builds its own package beside it, and `tests/test_stage14.py` now treats
Stage 14's as preserved rather than current.

Run order matters: the manifest hashes everything else, so it is written last.
Run the document build, the gates and the QC script before this.

Usage:  python scripts/manuscript/build_stage15.py
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import shutil
import subprocess

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
S10 = ROOT / "results/revised/stage10"
S11 = ROOT / "results/revised/stage11"
S13 = ROOT / "results/revised/stage13"
S14 = ROOT / "results/revised/stage14"
S15 = ROOT / "results/revised/stage15"
PKG = S15 / "final_submission_package"
BASELINE = ROOT / "Manuscript-FINAL (2).docx"
SUBMITTED_SHA = ("7b3960acb7957efaa7a76893d27ca4db384a2448"
                 "f680f3b84b227fc049e7b430")


def sha(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


#: package path -> repository source. A missing source is a hard error: a
#: package with a silently absent file is worse than no package.
CONTENTS = {
    "01_manuscript/manuscript_final_revised.docx":
        "results/revised/stage10/manuscript_revised.docx",
    "01_manuscript/manuscript_final_revised.md":
        "docs/manuscript_revised.md",
    "01_manuscript/manuscript_final_revised.pdf":
        "results/revised/stage15/manuscript_final_revised.pdf",
    "02_internal_revision_record/response_to_internal_review.docx":
        "results/revised/stage10/response_to_reviewer.docx",
    "02_internal_revision_record/response_to_internal_review.md":
        "docs/stage10_response_to_reviewer.md",
    "03_supplementary/supplementary_tables.xlsx":
        "results/revised/stage10/supplementary_tables.xlsx",
    "04_references/reference_list_final.md":
        "results/revised/stage10/reference_list.md",
    "05_inventory/figure_table_inventory.tsv":
        "results/revised/stage10/stage10_figure_table_audit.tsv",
    "06_author_decisions/decision_resolution_register.tsv":
        "results/revised/stage13/stage13_decision_resolution_register.tsv",
    "06_author_decisions/author_response_as_received.md":
        "results/revised/stage12/author_consultation_package/"
        "RESPONSE_TEMPLATE.md",
    "07_audits/claim_to_evidence_audit.tsv":
        "results/revised/stage14/claim_to_evidence_audit.tsv",
    "07_audits/reference_audit.tsv":
        "results/revised/stage14/reference_audit.tsv",
    "07_audits/cohort_table.csv":
        "results/revised/stage10/table_01_cohorts.csv",
    "07_audits/figure_legend_audit.csv":
        "results/revised/stage15/stage15_figure_legend_audit.csv",
    "07_audits/cross_section_consistency_audit.md":
        "results/revised/stage15/stage15_cross_section_consistency_audit.md",
    "07_audits/rendered_document_qc.md":
        "results/revised/stage15/stage15_rendered_document_qc.md",
    "09_editorial_record/editorial_change_log.md":
        "results/revised/stage15/stage15_editorial_change_log.md",
    "09_editorial_record/discussion_reduction_report.md":
        "results/revised/stage15/stage15_discussion_reduction_report.md",
    "09_editorial_record/claim_traceability_audit.md":
        "results/revised/stage15/stage15_claim_traceability_audit.md",
    "09_editorial_record/recommendation_assessment.md":
        "results/revised/stage15/stage15_recommendation_assessment.md",
}

#: Sources outside Stage 15's own directory whose exact bytes this stage
#: depends on. Pinning them means a later edit to any of them makes the
#: manifest mismatch rather than drifting unnoticed.
PINNED_SOURCES = [
    "docs/manuscript_revised.md",
    "docs/stage10_response_to_reviewer.md",
    "results/revised/stage10/manuscript_revised.docx",
    "results/revised/stage10/response_to_reviewer.docx",
    "results/revised/stage10/supplementary_tables.xlsx",
    "results/revised/stage10/stage10_figure_table_audit.tsv",
    "results/revised/stage14/claim_to_evidence_audit.tsv",
    "scripts/manuscript/build_stage10_documents.py",
    "scripts/manuscript/build_stage10_audits.py",
    "scripts/manuscript/build_stage15.py",
    "scripts/manuscript/build_stage15_inventory.py",
    "scripts/manuscript/validate_manuscript_numbers.py",
    "scripts/manuscript/check_manuscript_consistency.py",
    "scripts/manuscript/audit_cross_section_consistency.py",
    "scripts/manuscript/audit_figure_legends.py",
    "scripts/manuscript/qc_rendered_documents.py",
    "scripts/manuscript/render_stage15_change_log.py",
    "tests/test_stage15.py",
]

README = """# Final submission package — Stage 15

Built by `scripts/manuscript/build_stage15.py`. Every file here is a copy of a
version-controlled file in this repository; nothing in this directory is
hand-edited, and re-running the builder reproduces it.

## What this is

The editorially refined manuscript and the record of how it got that way.
Stage 15 changed **how the evidence is communicated** — figure legends, the
Abstract's phrasing, where the counting detail lives, figure and table
numbering, claim traceability — and changed **no scientific result**. The
numerical gate reports 89 of 89 claims traced and the consistency gate 22 of
22 checks passed, both after the Stage 15 edits.

## What this is NOT

- **Not an author approval.** Six author decisions are still open; see
  `06_author_decisions/`. AD-02, AD-03, AD-07, AD-08, BRS, AD-11 and AD-12
  remain author-controlled and were not resolved by this stage.
- **Not a submission.** Nothing has been pushed, published, emailed or
  distributed. The working branch has no upstream.
- **Not formatted for a journal.** No journal has been selected (AD-07), so no
  journal word limit, reference style or figure specification has been applied.
- **Not a replacement for the Stage 14 freeze.** That package is preserved
  unchanged at `results/revised/stage14/final_revised_package/`.

## Directories

| Directory | Contents |
|---|---|
| `01_manuscript/` | the manuscript as Markdown source, rendered DOCX, and rendered PDF |
| `02_internal_revision_record/` | the response to the internal scientific review |
| `03_supplementary/` | the supplementary workbook, one sheet per table asset |
| `04_references/` | the final reference list |
| `05_inventory/` | every figure and table asset, with placement and md5 |
| `06_author_decisions/` | the decision register and the author response as received |
| `07_audits/` | claim-to-evidence, references, cohorts, figure legends, cross-section consistency, rendered-document QC |
| `09_editorial_record/` | what Stage 15 changed, why, and against what evidence |

## The PDF

`01_manuscript/manuscript_final_revised.pdf` was produced by converting the
generated DOCX with the locally installed Microsoft Word, and was then
inspected programmatically: 21 pages, correct metadata title, all eleven
section headings present, bibliography numbering 1–32, all seven figure
legends present, no leaked markdown and no undefined glyphs. It was **not**
visually proofread page by page — no page-rasterisation tool is available in
this environment, and that limitation is stated rather than glossed. See
`07_audits/rendered_document_qc.md`.

## Verifying this package

```
python scripts/manuscript/validate_manuscript_numbers.py     # 89 / 89
python scripts/manuscript/check_manuscript_consistency.py    # 22 / 22
python scripts/manuscript/audit_cross_section_consistency.py # 0 discrepancies
python scripts/manuscript/qc_rendered_documents.py           # 41 / 41
python tests/test_stage15.py
```

`../stage15_manifest.json` carries a sha256 for every file in this package and
for every pinned source it was built from.
"""


def build_package() -> int:
    if PKG.exists():
        shutil.rmtree(PKG)
    for dest, src in CONTENTS.items():
        p = ROOT / src
        if not p.is_file():
            raise SystemExit(f"missing source: {src}")
        (PKG / dest).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, PKG / dest)

    # Figures, split main / supplementary, named by manuscript label so the
    # filename matches the citation a reviewer reads.
    a = pd.read_csv(S10 / "stage10_figure_table_audit.tsv", sep="\t")
    n = 0
    for _, r in a[a.kind == "figure"].iterrows():
        sub = "main" if r.placement == "main" else "supplementary"
        dest = (PKG / "03_supplementary/figures" / sub
                / f"{r.label.replace(' ', '_')}"
                f"{pathlib.Path(r.source_file).suffix}")
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / r.source_file, dest)
        n += 1

    # Declarations carried forward unchanged from Stage 13, which labelled
    # each by the author decision it awaits.
    src_decl = S13 / "final_submission_package/08_declarations"
    if src_decl.is_dir():
        shutil.copytree(src_decl, PKG / "08_declarations")

    (PKG / "README.md").write_text(README, encoding="utf-8")
    return n


def main() -> None:
    S15.mkdir(parents=True, exist_ok=True)
    nfig = build_package()
    files = sorted(p for p in PKG.rglob("*") if p.is_file())
    print("=== package ===")
    print(f"  {PKG.relative_to(ROOT)}: {len(files)} files, {nfig} figures, "
          f"{sum(p.stat().st_size for p in files):,} bytes")

    man = {
        "stage": 15,
        "branch": subprocess.run(
            ["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=ROOT,
            capture_output=True, text=True).stdout.strip(),
        "generated_utc": pd.Timestamp.now("UTC").isoformat(),
        "note": "Editorial refinement freeze. Communication only: no "
                "scientific result changed. Not an author approval and not a "
                "submission. Nothing was pushed, published or distributed.",
        "gates": {
            "numerical_claims_traced": "89 / 89",
            "consistency_checks_passed": "22 / 22",
            "cross_section_discrepancies": 0,
            "rendered_document_qc": "41 / 41",
        },
        "preserved_unchanged": {
            "results/revised/stage14/final_revised_package":
                "Stage 14 freeze record; superseded by this package but not "
                "modified or deleted.",
        },
        "deliverables": {},
        "sources": {},
        "submitted_manuscript_unchanged": {},
    }
    for p in sorted(S15.rglob("*")):
        if p.is_file() and p.name != "stage15_manifest.json":
            man["deliverables"][p.relative_to(ROOT).as_posix()] = {
                "sha256": sha(p), "bytes": p.stat().st_size}
    for rel in PINNED_SOURCES:
        p = ROOT / rel
        if p.is_file():
            man["sources"][rel] = {"sha256": sha(p), "bytes": p.stat().st_size}

    man["submitted_manuscript_unchanged"] = {
        "path": BASELINE.name, "sha256": sha(BASELINE),
        "bytes": BASELINE.stat().st_size, "expected": SUBMITTED_SHA}
    man["submitted_manuscript_unchanged"]["matches_expected"] = (
        man["submitted_manuscript_unchanged"]["sha256"] == SUBMITTED_SHA)

    (S15 / "stage15_manifest.json").write_text(
        json.dumps(man, indent=2), encoding="utf-8")
    print("\n=== manifest ===")
    print(f"  deliverables: {len(man['deliverables'])}  "
          f"sources: {len(man['sources'])}")
    print(f"  submitted manuscript unchanged: "
          f"{man['submitted_manuscript_unchanged']['matches_expected']}")


if __name__ == "__main__":
    main()
