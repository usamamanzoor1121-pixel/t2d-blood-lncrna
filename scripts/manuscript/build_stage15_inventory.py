#!/usr/bin/env python3
"""
Rebuild stage15_file_inventory.csv, idempotently this time.

The first 15 rows are the BASELINE snapshot taken before any Stage 15 edit;
their hashes are the pre-edit hashes and are preserved exactly. Everything
after them is regenerated from disk on each run, so re-running cannot
accumulate rows or relabel the baseline.

Two files are deliberately excluded from the final rows: this inventory itself
and stage15_manifest.json. A file cannot record its own hash without being
stale the moment it is written, and the manifest already hashes everything
(itself excepted, for the same reason).
"""
import csv
import hashlib
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]
INV = ROOT / "results/revised/stage15/stage15_file_inventory.csv"
FIELDS = ["path", "role", "snapshot", "bytes", "sha256"]

with INV.open(encoding="utf-8") as fh:
    existing = list(csv.DictReader(fh))
baseline = [r for r in existing if r.get("snapshot", "baseline (pre-edit)")
            == "baseline (pre-edit)"][:15]
assert len(baseline) == 15, f"expected 15 baseline rows, found {len(baseline)}"

rows = [{"path": r["path"], "role": r["role"],
         "snapshot": "baseline (pre-edit)",
         "bytes": r["bytes"], "sha256": r["sha256"]} for r in baseline]

SELF_EXCLUDED = {
    "results/revised/stage15/stage15_file_inventory.csv",
    "results/revised/stage15/stage15_manifest.json",
}

WRITTEN = {
    "docs/manuscript_revised.md":
        "canonical manuscript source, after 21 Stage 15 edits",
    "scripts/manuscript/build_stage10_documents.py":
        "document generator: DOCX title, claim-audit path, non-tabular source "
        "skip, recursive inline renderer",
    "scripts/manuscript/build_stage10_audits.py":
        "asset/reference audit builder: figure re-mapping, table renumbering",
    "scripts/manuscript/audit_figure_legends.py":
        "NEW - figure legends measured against eight standalone criteria",
    "scripts/manuscript/audit_cross_section_consistency.py":
        "NEW - quantities restated across sections, numbering, legend coverage",
    "scripts/manuscript/qc_rendered_documents.py":
        "NEW - QC of the rendered DOCX, workbook, PDF and figure files",
    "scripts/manuscript/render_stage15_change_log.py":
        "NEW - renders the edit log into the change-log deliverable",
    "scripts/manuscript/build_stage15.py":
        "NEW - submission package, README and manifest",
    "tests/test_stage10.py":
        "workbook README check replaced with two stricter checks",
    "tests/test_stage14.py":
        "package currency re-scoped to a preserved freeze; manifest drift "
        "pinned to the files Stage 15 advanced",
    "tests/test_stage15.py": "NEW - 118 Stage 15 assertions",
    "results/revised/stage10/manuscript_revised.docx": "regenerated",
    "results/revised/stage10/response_to_reviewer.docx": "regenerated",
    "results/revised/stage10/supplementary_tables.xlsx": "regenerated",
    "results/revised/stage10/stage10_figure_table_audit.tsv": "regenerated",
    "results/revised/stage15/manuscript_final_revised.pdf":
        "NEW - PDF render via the locally installed Word, 21 pages",
}
for p in sorted((ROOT / "results/revised/stage15").iterdir()):
    if p.is_file():
        WRITTEN.setdefault(f"results/revised/stage15/{p.name}",
                           "Stage 15 deliverable")

PRESERVED = {
    "Manuscript-FINAL (2).docx":
        "originally submitted manuscript - NOT MODIFIED, sha256 unchanged "
        "since Stage 0",
    "results/revised/stage14/final_submission_package": None,
    "results/revised/stage14/final_revised_package/01_manuscript/"
    "manuscript_final_revised.docx":
        "Stage 14 freeze record - NOT MODIFIED, superseded but preserved",
    "results/revised/stage14/stage14_manifest.json":
        "Stage 14 manifest - NOT REBUILT; pins its own expected drift",
}


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


for group, role_map in (("final (post-edit)", WRITTEN),
                        ("preserved unchanged", PRESERVED)):
    for rel, role in role_map.items():
        if role is None or rel in SELF_EXCLUDED:
            continue
        p = ROOT / rel
        if p.is_file():
            rows.append({"path": rel, "role": role, "snapshot": group,
                         "bytes": str(p.stat().st_size), "sha256": sha(p)})

with INV.open("w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=FIELDS)
    w.writeheader()
    w.writerows(rows)

counts = {}
for r in rows:
    counts[r["snapshot"]] = counts.get(r["snapshot"], 0) + 1
print(f"wrote {INV.name}: {len(rows)} rows")
for k, v in counts.items():
    print(f"  {k}: {v}")
print(f"  excluded as self-referential: {sorted(SELF_EXCLUDED)}")
