#!/usr/bin/env python3
"""
build_stage14.py — Stage 14 package, audits and manifest.

Generates the machine-checkable Stage 14 deliverables from committed evidence:
the reference audit, the figure/table audit, the claim-to-evidence audit, the
final revised package and a JSON manifest with sha256 checksums.

The narrative reports (scientific_revision_report.md, journal_fit_assessment.md
and so on) are written separately, because they are argument rather than
derivation.

Run order matters: the manifest hashes everything else, so it is written last.

Usage:  python3 scripts/manuscript/build_stage14.py
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import re
import shutil

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
S10 = ROOT / "results/revised/stage10"
S11 = ROOT / "results/revised/stage11"
S13 = ROOT / "results/revised/stage13"
S14 = ROOT / "results/revised/stage14"
PKG = S14 / "final_revised_package"
MS = ROOT / "docs/manuscript_revised.md"
RESP = ROOT / "docs/stage10_response_to_reviewer.md"


def sha(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# --------------------------------------------------------------------------
def reference_audit() -> pd.DataFrame:
    """Re-derive the reference audit from the manuscript as it now stands,
    and additionally verify the rendered DOCX numbering, which is where the
    Stage 14 defect actually lived."""
    from docx import Document
    ra = pd.read_csv(S11 / "stage11_reference_final_audit.tsv", sep="\t",
                     dtype=str).fillna("")
    body = MS.read_text(encoding="utf-8").split("## References")[0]
    cited: set[int] = set()
    for m in re.finditer(r"\[(\d+(?:\s*[,–-]\s*\d+)*)\]", body):
        for part in m.group(1).replace("–", "-").split(","):
            part = part.strip()
            if "-" in part:
                a, b = part.split("-")
                cited.update(range(int(a), int(b) + 1))
            elif part.isdigit():
                cited.add(int(part))

    d = Document(S10 / "manuscript_revised.docx")
    paras = list(d.paragraphs)
    idx = next(i for i, x in enumerate(paras)
               if x.text.strip().lower() == "references")
    docx_nums = []
    for x in paras[idx + 1:]:
        m = re.match(r"^\s*(\d+)\.\s", x.text)
        if m:
            docx_nums.append(int(m.group(1)))
    autolist = sum(1 for x in paras
                   if x.style.name == "List Number" and x.text.strip())

    rows = []
    for _, r in ra.iterrows():
        n = int(r.ref_number)
        rows.append({
            "ref_number": n,
            "origin": r.origin,
            "citation": r.citation,
            "pmid": r.pmid,
            "doi": r.doi,
            "cited_in_text": "yes" if n in cited else "NO",
            "n_citations": r.n_citations_in_body,
            "rendered_number_in_docx": (docx_nums[n - 1]
                                        if n - 1 < len(docx_nums) else "MISSING"),
            "numbering_correct": ("yes" if n - 1 < len(docx_nums)
                                  and docx_nums[n - 1] == n else "NO"),
            "metadata_verification": r.metadata_source,
            "limitation": r.limitation,
        })
    df = pd.DataFrame(rows)
    df.attrs["summary"] = {
        "total_references": len(df),
        "total_distinct_in_text_citations": len(cited),
        "citation_range": f"{min(cited)}-{max(cited)}" if cited else "none",
        "orphan_references": df.loc[df.cited_in_text == "NO",
                                    "ref_number"].tolist(),
        "missing_from_bibliography": sorted(
            set(range(1, max(cited) + 1)) - set(df.ref_number.astype(int))
        ) if cited else [],
        "duplicate_numbers": [int(n) for n in df.ref_number
                              if list(df.ref_number).count(n) > 1],
        "docx_entries_found": len(docx_nums),
        "docx_numbering_contiguous_1_to_n": docx_nums == list(
            range(1, len(docx_nums) + 1)),
        "list_number_autonumbered_paragraphs_remaining": autolist,
    }
    return df


def figure_table_audit() -> pd.DataFrame:
    a = pd.read_csv(S11 / "stage11_asset_final_audit.tsv", sep="\t")
    ms = MS.read_text(encoding="utf-8")
    cited = set()
    order = []
    for m in re.finditer(r"\b(Figures?|Tables?)\s+((?:S?\d+[a-z]?)"
                         r"(?:\s*(?:,|and|-|–)\s*S?\d+[a-z]?)*)", ms):
        kind = "Figure" if m.group(1).lower().startswith("fig") else "Table"
        for num in re.findall(r"S?\d+[a-z]?", m.group(2)):
            lab = f"{kind} {num}"
            cited.add(lab)
            if lab not in order:
                order.append(lab)
    a = a.copy()
    a["cited_in_text"] = a.label.apply(lambda x: "yes" if x in cited else "no")
    a["first_citation_order"] = a.label.apply(
        lambda x: order.index(x) + 1 if x in order else "")
    return a


def build_package() -> int:
    if PKG.exists():
        shutil.rmtree(PKG)
    contents = {
        "01_manuscript/manuscript_final_revised.docx":
            "results/revised/stage10/manuscript_revised.docx",
        "01_manuscript/manuscript_final_revised.md":
            "docs/manuscript_revised.md",
        "02_internal_revision_record/response_to_internal_review.docx":
            "results/revised/stage10/response_to_reviewer.docx",
        "02_internal_revision_record/response_to_internal_review.md":
            "docs/stage10_response_to_reviewer.md",
        "03_supplementary/supplementary_tables.xlsx":
            "results/revised/stage10/supplementary_tables.xlsx",
        "04_references/reference_list_final.md":
            "results/revised/stage10/reference_list.md",
        "05_inventory/figure_table_inventory.tsv":
            "results/revised/stage14/figure_table_audit.tsv",
        "06_author_decisions/decision_resolution_register.tsv":
            "results/revised/stage13/stage13_decision_resolution_register.tsv",
        "06_author_decisions/author_response_as_received.md":
            "results/revised/stage12/author_consultation_package/"
            "RESPONSE_TEMPLATE.md",
        "07_audits/claim_audit.tsv":
            "results/revised/stage10/stage10_claim_audit.tsv",
        "07_audits/reference_audit.tsv":
            "results/revised/stage14/reference_audit.tsv",
        "07_audits/cohort_table.csv":
            "results/revised/stage10/table_01_cohorts.csv",
    }
    for dest, src in contents.items():
        p = ROOT / src
        if not p.is_file():
            raise SystemExit(f"missing source: {src}")
        (PKG / dest).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, PKG / dest)

    # Figures, split main / supplementary, named by manuscript label.
    a = pd.read_csv(S11 / "stage11_asset_final_audit.tsv", sep="\t")
    n = 0
    for _, r in a[a.kind == "figure"].iterrows():
        sub = "main" if r.placement_proposed == "main" else "supplementary"
        dest = (PKG / "03_supplementary/figures" / sub
                / f"{r.label.replace(' ', '_')}"
                f"{pathlib.Path(r.source_file).suffix}")
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / r.source_file, dest)
        n += 1
    # Declarations carried forward from Stage 13, which labelled each by status.
    src_decl = S13 / "final_submission_package/08_declarations"
    if src_decl.is_dir():
        shutil.copytree(src_decl, PKG / "08_declarations")
    return n


def main() -> None:
    S14.mkdir(parents=True, exist_ok=True)

    ref = reference_audit()
    ref.to_csv(S14 / "reference_audit.tsv", sep="\t", index=False)
    summ = ref.attrs["summary"]
    print("=== reference audit ===")
    for k, v in summ.items():
        print(f"  {k}: {v}")

    fta = figure_table_audit()
    fta.to_csv(S14 / "figure_table_audit.tsv", sep="\t", index=False)
    print(f"\n=== figure/table audit ===")
    print(f"  assets: {len(fta)}  main: {(fta.placement_proposed=='main').sum()}"
          f"  cited: {(fta.cited_in_text=='yes').sum()}")
    uncited_main = fta[(fta.placement_proposed == "main")
                       & (fta.cited_in_text == "no")].label.tolist()
    print(f"  main-text but uncited: {uncited_main or 'none'}")

    # The claim-to-evidence audit is produced by the numerical gate itself,
    # so the audit and the gate cannot disagree about what was checked.
    import subprocess
    subprocess.run(
        ["python", str(ROOT / "scripts/manuscript/validate_manuscript_numbers.py"),
         "--dump", str(S14 / "claim_to_evidence_audit.tsv")],
        cwd=ROOT, check=True, capture_output=True)
    cte = pd.read_csv(S14 / "claim_to_evidence_audit.tsv", sep="\t")
    print(f"\n=== claim-to-evidence audit ===")
    print(f"  claims checked: {len(cte)}  "
          f"traced: {(cte.status=='traced').sum()}  "
          f"untraced: {(cte.status!='traced').sum()}")

    nfig = build_package()
    files = sorted(p for p in PKG.rglob("*") if p.is_file())
    print(f"\n=== package ===")
    print(f"  {PKG.relative_to(ROOT)}: {len(files)} files, {nfig} figures, "
          f"{sum(p.stat().st_size for p in files):,} bytes")

    # Manifest, last.
    man = {
        "stage": 14,
        "branch": "scientific-revision-medvedeva",
        "generated_utc": pd.Timestamp.now('UTC').isoformat(),
        "note": "Controlled revision freeze. Not an author approval and not a "
                "submission. Nothing was pushed, published or distributed.",
        "deliverables": {},
        "sources": {},
        "submitted_manuscript_unchanged": {},
    }
    for p in sorted(S14.rglob("*")):
        if p.is_file() and p.name != "stage14_manifest.json":
            man["deliverables"][p.relative_to(ROOT).as_posix()] = {
                "sha256": sha(p), "bytes": p.stat().st_size}
    for rel in ["docs/manuscript_revised.md",
                "docs/stage10_response_to_reviewer.md",
                "results/revised/stage10/manuscript_revised.docx",
                "results/revised/stage10/response_to_reviewer.docx",
                "results/revised/stage10/supplementary_tables.xlsx",
                "scripts/manuscript/build_stage10_documents.py",
                "scripts/manuscript/validate_manuscript_numbers.py",
                "scripts/manuscript/check_manuscript_consistency.py",
                "scripts/manuscript/build_stage14.py",
                "tests/test_stage14.py"]:
        p = ROOT / rel
        if p.is_file():
            man["sources"][rel] = {"sha256": sha(p), "bytes": p.stat().st_size}
    base = ROOT / "Manuscript-FINAL (2).docx"
    man["submitted_manuscript_unchanged"] = {
        "path": base.name, "sha256": sha(base), "bytes": base.stat().st_size,
        "expected": "7b3960acb7957efaa7a76893d27ca4db384a2448f680f3b84b227fc0"
                    "49e7b430"}
    man["submitted_manuscript_unchanged"]["matches_expected"] = (
        man["submitted_manuscript_unchanged"]["sha256"]
        == man["submitted_manuscript_unchanged"]["expected"])
    (S14 / "stage14_manifest.json").write_text(
        json.dumps(man, indent=2), encoding="utf-8")
    print(f"\n=== manifest ===")
    print(f"  deliverables: {len(man['deliverables'])}  "
          f"sources: {len(man['sources'])}")
    print(f"  submitted manuscript unchanged: "
          f"{man['submitted_manuscript_unchanged']['matches_expected']}")


if __name__ == "__main__":
    main()
