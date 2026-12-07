#!/usr/bin/env python3
"""
qc_rendered_documents.py — Stage 15 QC of the RENDERED deliverables.

The gates in `validate_manuscript_numbers.py` and
`check_manuscript_consistency.py` read the markdown source. This script reads
what a reviewer actually receives: the DOCX, the supplementary workbook, the
PDF, and the figure files. Two Stage 15 defects were visible only here and
nowhere in the source — a stale DOCX core title, and four literal backticks
that survived into the DOCX and PDF because the inline renderer did not
recurse into nested spans.

Reports every check; exits non-zero if any fails.

Usage:  python scripts/manuscript/qc_rendered_documents.py
        python scripts/manuscript/qc_rendered_documents.py --md > report.md
"""
from __future__ import annotations

import csv
import hashlib
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
S10 = ROOT / "results/revised/stage10"
S15 = ROOT / "results/revised/stage15"
DOCX = S10 / "manuscript_revised.docx"
XLSX = S10 / "supplementary_tables.xlsx"
PDF = S15 / "manuscript_final_revised.pdf"
AUDIT = S10 / "stage10_figure_table_audit.tsv"

# This script prints scientific notation (e.g. "4.9x10-4" with superscripts)
# and en-dashes. A Windows console defaults to cp1252, which cannot encode
# them, so an unguarded print raises UnicodeEncodeError on one interpreter and
# not the other. Force UTF-8 so the script is interpreter-independent.
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")


TITLE = ("Assessing the reproducibility of whole-blood transcriptomic signals "
         "in type 2 diabetes")
HEADINGS = ["Abstract", "1. Introduction", "2. Methods", "3. Results",
            "4. Discussion", "4.1 Limitations", "5. Conclusions",
            "Statements", "Figure legends", "Table notes", "References"]

results: list[tuple[str, str, bool, str]] = []


def check(group: str, name: str, ok: bool, detail: str = "") -> None:
    results.append((group, name, bool(ok), detail))


def leaks(text: str) -> dict[str, int]:
    """Markdown syntax that should never survive into a rendered document."""
    return {
        "bold asterisks": len(re.findall(r"\*\*", text)),
        "backticks": text.count("`"),
        "ATX headings": len(re.findall(r"(?m)^#{1,4} ", text)),
        "pipe table rows": len(re.findall(r"(?m)^\|", text)),
        "markdown links": len(re.findall(r"\]\(http", text)),
    }


# ======================================================================= DOCX
G = "manuscript DOCX"
check(G, "the rendered manuscript DOCX exists", DOCX.is_file(), str(DOCX.name))
doc_text = ""
if DOCX.is_file():
    try:
        from docx import Document
        d = Document(str(DOCX))
        core = d.core_properties
        check(G, "the core title is the current manuscript title",
              TITLE in (core.title or ""), repr(core.title))
        check(G, "no superseded title survives in the metadata",
              "No reproducible whole-blood lncRNA signature"
              not in (core.title or ""), "")
        # INVERTED, not deleted. This used to require the DOCX comments to cite
        # results/revised/stage14/claim_to_evidence_audit.tsv. Document
        # properties travel with the file to the journal, and an internal audit
        # path is internal audit material, so the requirement is now the
        # opposite: the comments describe the study and carry no pointer into
        # the project's own audit apparatus.
        _c = core.comments or ""
        check(G, "the core comments describe the study",
              "whole-blood type 2 diabetes cohorts" in _c, _c[:70])
        check(G, "the core comments carry no internal audit pointer",
              not re.search(r"(?i)stage\d+|claim_to_evidence|results/revised", _c),
              _c[:70])
        paras = list(d.paragraphs)
        texts = [p.text for p in paras]
        doc_text = "\n".join(texts)
        styled = {p.text.strip() for p in paras
                  if (p.style.name or "").startswith("Heading")}
        missing = [h for h in HEADINGS if h not in styled]
        check(G, "every top-level section renders as a Word heading",
              not missing, f"missing: {missing}" if missing else
              f"{len(HEADINGS)} headings")
        # Bibliography numbering: Word's List Number style numbers one
        # continuous sequence per document, which once rendered the 32
        # references as 16-47. Literal numerals keep this deterministic.
        # Scope to the paragraphs AFTER the References heading: the numbered
        # Limitations items match the same shape and would inflate the count.
        after = texts[texts.index("References") + 1:] \
            if "References" in texts else []
        refs = [t.strip() for t in after
                if re.match(r"^\d{1,2}\. [A-Z]", t.strip())]
        rnums = [int(t.split(".", 1)[0]) for t in refs]
        check(G, "the bibliography numbers 1..32 with 32 entries",
              rnums == list(range(1, 33)),
              f"first {rnums[:3]}, max {max(rnums) if rnums else '-'}, "
              f"{len(refs)} entries")
        for k, n in leaks(doc_text).items():
            check(G, f"no markdown leaked into the DOCX: {k}", n == 0,
                  f"{n} found")
        leg = [t for t in texts if re.match(r"^Figure \d\. ", t.strip())]
        check(G, "all seven figure legends render as paragraphs",
              len(leg) == 7, f"{len(leg)} found")
        check(G, "the table-notes section renders",
              any(t.strip().startswith("Note to Table 3") for t in texts), "")
        check(G, "the byline and affiliations render",
              any("Usama Manzoor" in t for t in texts)
              and any("Jinnah Sindh Medical University" in t for t in texts),
              "")
        check(G, "no internal repository note reaches the document",
              "Manuscript-FINAL (2).docx" not in doc_text
              and "Author approval is required" not in doc_text, "")
        check(G, "the validation-device comparison renders as a real table",
              len(d.tables) >= 1
              and "Device" in d.tables[0].cell(0, 0).text,
              f"{len(d.tables)} table(s)")
        runs = sum(len(p.runs) for p in paras)
        check(G, "the document has substantive content",
              len(paras) > 150 and runs > 400,
              f"{len(paras)} paragraphs, {runs} runs")
    except ImportError:
        check(G, "python-docx available to read the DOCX back", False,
              "python-docx not installed")

# ======================================================================= XLSX
G = "supplementary workbook"
check(G, "the supplementary workbook exists", XLSX.is_file(), XLSX.name)
if XLSX.is_file():
    try:
        import pandas as pd
        sheets = pd.read_excel(XLSX, sheet_name=None, nrows=1)
        check(G, "the workbook has a README sheet", "README" in sheets,
              f"{len(sheets)} sheets")
        readme = pd.read_excel(XLSX, sheet_name="README")
        exported = {s for s in sheets if s != "README"}
        documented = set(readme["Sheet"].astype(str))
        check(G, "every exported sheet appears in the README",
              exported <= documented,
              f"{len(exported)} exported, {len(documented)} documented")
        check(G, "every README row names a committed source file",
              readme["Committed source file"].astype(str)
              .str.strip().ne("").all(), "")
        check(G, "every README row carries the source md5",
              readme["Source md5"].astype(str).str.len().ge(32).all(), "")
        # A table defined inline in the manuscript has no data file to export.
        # It must be recorded with its reason, never silently dropped.
        ne = readme[readme["Sheet"].astype(str) == "(not exported)"]
        check(G, "inline tables are recorded as not exported, with a reason",
              len(ne) == 0 or ne["Contents"].str.contains("inline").all(),
              f"{len(ne)} not-exported row(s)")
    except ImportError:
        check(G, "pandas available to read the workbook back", False,
              "pandas not installed")

# ======================================================================== PDF
# The PDF is rendered through Word, which is not available on every host, and
# it lives in an internal packaging directory that is excluded from the public
# release. Its absence is therefore a fact about the environment, not a defect
# in the manuscript: report it as a skip and check it wherever it exists.
# Failing here made a clean public clone report a broken manuscript.
G = "manuscript PDF"
if not PDF.is_file():
    print(f"  [SKIP] {G}: no PDF render present at "
          f"{PDF.relative_to(ROOT)}; rendering needs Word, and the file is "
          "not part of the public release. 11 checks not run.")
else:
    check(G, "a PDF render exists", True, f"{PDF.stat().st_size:,} bytes")
if PDF.is_file():
    try:
        import pypdf
        r = pypdf.PdfReader(str(PDF))
        check(G, "the PDF parses and is not encrypted",
              not r.is_encrypted and len(r.pages) > 0,
              f"{len(r.pages)} pages")
        check(G, "the PDF metadata title is the current title",
              TITLE in (r.metadata.title or ""), repr(r.metadata.title))
        ptext = "\n".join(p.extract_text() or "" for p in r.pages)
        pmissing = [h for h in HEADINGS if h not in ptext]
        check(G, "every section heading appears in the PDF text",
              not pmissing, f"missing: {pmissing}" if pmissing else "all 11")
        rsec = ptext.split("References", 1)[-1]
        pnums = [int(m.group(1))
                 for m in re.finditer(r"(?m)^\s*(\d{1,2})\.\s", rsec)]
        check(G, "the PDF bibliography numbers 1..32",
              pnums[:3] == [1, 2, 3] and pnums and max(pnums) == 32,
              f"first {pnums[:3]}, max {max(pnums) if pnums else '-'}, "
              f"{len(pnums)} entries")
        for k, n in leaks(ptext).items():
            check(G, f"no markdown leaked into the PDF: {k}", n == 0,
                  f"{n} found")
        pseg = (ptext.split("Figure legends", 1)[1].split("Table notes", 1)[0]
                if "Figure legends" in ptext else "")
        plg = sorted(set(int(m.group(1))
                         for m in re.finditer(r"Figure (\d)\.", pseg)))
        check(G, "all seven figure legends appear in the PDF",
              plg == list(range(1, 8)), f"found {plg}")
        check(G, "the PDF carries no undefined glyphs",
              "�" not in ptext,
              f"{ptext.count(chr(0xfffd))} replacement chars")
    except ImportError:
        check(G, "pypdf available to read the PDF back", False,
              "pypdf not installed")

# ==================================================================== figures
G = "figure files"
check(G, "the figure/table audit exists", AUDIT.is_file(), AUDIT.name)
if AUDIT.is_file():
    with AUDIT.open(encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t")
                if r["kind"] == "figure" and r["placement"] == "main"]
    check(G, "the audit lists seven main-text figures", len(rows) == 7,
          f"{len(rows)} listed")
    bad_missing, bad_hash, bad_type = [], [], []
    for r in rows:
        p = ROOT / r["source_file"]
        if not p.is_file() or p.stat().st_size == 0:
            bad_missing.append(r["label"])
            continue
        if p.suffix.lower() != ".png" or p.read_bytes()[:8] != \
                b"\x89PNG\r\n\x1a\n":
            bad_type.append(r["label"])
        if hashlib.md5(p.read_bytes()).hexdigest() != r["md5"]:
            bad_hash.append(r["label"])
    check(G, "every main figure file exists and is non-empty",
          not bad_missing, f"missing: {bad_missing}" if bad_missing else "7/7")
    check(G, "every main figure is a real PNG", not bad_type,
          f"bad: {bad_type}" if bad_type else "7/7")
    check(G, "every main figure matches the md5 recorded in the audit",
          not bad_hash, f"mismatched: {bad_hash}" if bad_hash else "7/7")
    sec = {r["label"]: r["manuscript_section"] for r in rows}
    check(G, "every main figure is assigned a manuscript section",
          all(v.strip() for v in sec.values()), "")

# ===================================================================== report
failed = [r for r in results if not r[2]]
if "--md" in sys.argv:
    print("# Stage 15 — rendered-document QC\n")
    print("What a reviewer receives, checked against what the source says it")
    print("should be. The source-level gates cannot see these properties: two")
    print("Stage 15 defects — a stale DOCX core title and four literal")
    print("backticks surviving into the DOCX and PDF — were visible only here.\n")
    print(f"**{len(results) - len(failed)} of {len(results)} checks pass.**\n")
    last = None
    for group, name, ok, detail in results:
        if group != last:
            print(f"\n## {group}\n")
            print("| Check | Result | Detail |")
            print("|---|---|---|")
            last = group
        print(f"| {name} | {'pass' if ok else '**FAIL**'} | {detail} |")
    print("\n## Failures\n")
    print("None." if not failed else
          "\n".join(f"- **{g}** — {n} ({d})" for g, n, _, d in failed))
else:
    last = None
    for group, name, ok, detail in results:
        if group != last:
            print(f"\n=== {group} ===")
            last = group
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}"
              + (f"  — {detail}" if detail else ""))
    print(f"\n{len(results) - len(failed)} of {len(results)} checks passed.")

sys.exit(1 if failed else 0)
