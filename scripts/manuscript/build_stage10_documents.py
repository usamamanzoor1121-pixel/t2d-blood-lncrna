#!/usr/bin/env python3
"""
build_stage10_documents.py — render the Stage 10 deliverables.

Produces, under `results/revised/stage10/`:
  * `manuscript_revised.docx`     from `docs/manuscript_revised.md`
  * `response_to_reviewer.docx`   from `docs/stage10_response_to_reviewer.md`
  * `supplementary_tables.xlsx`   from the sources named in the figure/table
                                  audit

THE BASELINE DOCX IS NEVER OPENED FOR WRITING. The revised manuscript is a new
file with a different name, per the Stage 10 design.

WHY A LOCAL RENDERER rather than pandoc: pandoc is not installed here, and the
markdown actually used is small (ATX headings, paragraphs, bullet and numbered
lists, blockquotes, pipe tables, `**bold**`, `*italic*`, `` `code` ``). A
30-line renderer that handles exactly that is easier to audit than a dependency
whose behaviour on this input would still have to be checked.

SUPPLEMENTARY WORKBOOK. Two sheets are filtered rather than dumped whole, and
each filter is stated on the README sheet next to the full committed path:
  * S2 (gene coverage) keeps genes evaluable in >=3 cohorts, which is the set
    the analysis actually used;
  * S3 (stability) keeps rows that are either significant in the full analysis
    or classified as anything other than `inconclusive`.
Nothing is silently truncated. Every other sheet is the complete table.

Usage:  python3 scripts/manuscript/build_stage10_documents.py
"""
from __future__ import annotations

import hashlib
import pathlib
import re
import sys

import pandas as pd
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Pt, RGBColor

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results/revised/stage10"
BASELINE = ROOT / "Manuscript-FINAL (2).docx"

_INLINE = re.compile(r"(\*\*.+?\*\*|\*(?!\*).+?\*|`.+?`)")


def _add_runs(par, text: str, *, bold: bool = False,
              italic: bool = False) -> None:
    """Emit text into `par`, honouring bold / italic / code spans.

    RECURSIVE, because inline spans nest. The references preamble is one
    italic span that contains two code spans, and a flat single pass emitted
    the whole thing as italic text with the backticks still in it — four
    literal backticks reached the rendered DOCX and PDF. Each span now styles
    its own content and recurses, so a code span inside an italic span is a
    monospace italic run rather than a backtick.
    """
    for piece in _INLINE.split(text):
        if not piece:
            continue
        if piece.startswith("**") and piece.endswith("**") and len(piece) > 4:
            _add_runs(par, piece[2:-2], bold=True, italic=italic)
        elif (piece.startswith("*") and not piece.startswith("**")
              and piece.endswith("*") and len(piece) > 2):
            _add_runs(par, piece[1:-1], bold=bold, italic=True)
        elif piece.startswith("`") and piece.endswith("`") and len(piece) > 2:
            r = par.add_run(piece[1:-1])
            r.font.name = "Consolas"
            r.font.size = Pt(9)
            r.bold = bold or None
            r.italic = italic or None
        else:
            r = par.add_run(piece)
            r.bold = bold or None
            r.italic = italic or None


#: A list item continues onto the next source line when that line is indented
#: and is not itself a new block. The markdown is hard-wrapped at ~78
#: characters, so most numbered Limitations and bullet items span two or three
#: lines. Rendering each source line as its own Word paragraph left the tail of
#: an item sitting outside the list as an orphaned, un-indented paragraph --
#: visible in the DOCX and the PDF -- so the continuation lines are folded back
#: into the item they belong to.
_NEW_BLOCK = re.compile(r"^(?:[-*+] |\d+\. |#|>|\||---)")


def _list_item_lines(lines: list[str], i: int) -> int:
    """Index one past the last source line belonging to the item starting at i."""
    j = i + 1
    while j < len(lines):
        raw = lines[j]
        if not raw.strip():
            break
        if not raw[:1].isspace():          # a continuation line is indented
            break
        if _NEW_BLOCK.match(raw.strip()):  # a nested block, not a continuation
            break
        j += 1
    return j


def _list_item_text(lines: list[str], i: int, head: str) -> str:
    """The item's full text, continuation lines folded in with single spaces."""
    j = _list_item_lines(lines, i)
    return " ".join([head] + [lines[k].strip() for k in range(i + 1, j)])


def _table(doc: Document, rows: list[list[str]]) -> None:
    if not rows:
        return
    t = doc.add_table(rows=len(rows), cols=len(rows[0]))
    t.style = "Table Grid"
    for i, row in enumerate(rows):
        for j, cell in enumerate(row[: len(rows[0])]):
            c = t.cell(i, j)
            c.text = ""
            par = c.paragraphs[0]
            par.paragraph_format.space_after = Pt(2)
            _add_runs(par, cell.strip())
            if i == 0:
                for r in par.runs:
                    r.bold = True
    doc.add_paragraph()


def md_to_docx(md_path: pathlib.Path, docx_path: pathlib.Path,
               title: str) -> Document:
    doc = Document()
    style = doc.styles["Normal"]
    style.font.name = "Calibri"
    style.font.size = Pt(11)
    style.paragraph_format.space_after = Pt(6)

    core = doc.core_properties
    core.title = title
    # Document properties travel with the file to the journal, so they describe
    # the paper, not the project's internal audit apparatus.
    core.comments = ("Secondary analysis of seven public whole-blood type 2 "
                     "diabetes cohorts (456 samples). Every numerical value "
                     "reported is derived from the committed analytical "
                     "outputs that accompany the manuscript.")

    lines = md_path.read_text(encoding="utf-8").splitlines()
    i, pending, tbl = 0, [], []

    def flush_par() -> None:
        nonlocal pending
        if pending:
            par = doc.add_paragraph()
            par.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            _add_runs(par, " ".join(pending))
            pending = []

    def flush_tbl() -> None:
        nonlocal tbl
        if tbl:
            _table(doc, tbl)
            tbl = []

    while i < len(lines):
        ln = lines[i]
        s = ln.strip()

        if s.startswith("|"):
            cells = [c for c in s.strip("|").split("|")]
            if not all(set(c.strip()) <= set("-: ") for c in cells):
                flush_par()
                tbl.append(cells)
            i += 1
            continue
        flush_tbl()

        if not s:
            flush_par()
        elif s == "---":
            flush_par()
        elif s.startswith("#"):
            flush_par()
            level = len(s) - len(s.lstrip("#"))
            doc.add_heading(s.lstrip("# ").strip(), level=min(level, 4))
        elif s.startswith(">"):
            flush_par()
            body = s.lstrip("> ").strip()
            j = i + 1
            while j < len(lines) and lines[j].strip().startswith(">"):
                body += " " + lines[j].strip().lstrip("> ").strip()
                j += 1
            par = doc.add_paragraph(style="Intense Quote")
            _add_runs(par, body)
            i = j
            continue
        elif re.match(r"^[-*+] ", s):
            flush_par()
            par = doc.add_paragraph(style="List Bullet")
            _add_runs(par, _list_item_text(lines, i, s[2:]))
            i = _list_item_lines(lines, i)
            continue
        elif re.match(r"^\d+\. ", s):
            flush_par()
            # Keep the literal number from the source and do NOT use Word's
            # "List Number" style. Word numbers that style as one continuous
            # sequence per document, so the 15 numbered Limitations items and
            # the 32 bibliography entries shared a single list: the references
            # rendered as 16-47 while the body cited [1]-[32]. Emitting the
            # number as text makes the output deterministic, independent of
            # Word's list state, and readable by extraction tools.
            par = doc.add_paragraph()
            par.paragraph_format.left_indent = Pt(18)
            par.paragraph_format.first_line_indent = Pt(-18)
            _add_runs(par, _list_item_text(lines, i, s))
            i = _list_item_lines(lines, i)
            continue
        else:
            pending.append(s)
        i += 1

    flush_par()
    flush_tbl()
    doc.save(docx_path)
    return doc


# --------------------------------------------------------------------------
#: audit label -> (filter, description). Keys are the labels the figure/table
#: audit uses, so a renamed table cannot silently lose its filter.
_FILTERS = {
    "Table 3": (
        lambda d: d[(pd.to_numeric(d["padj_full"], errors="coerce") < 0.05)
                    | (d["stability_class"] != "inconclusive")],
        "rows significant in the full analysis, or classified as other than "
        "'inconclusive'"),
    "Table S2": (
        lambda d: d[pd.to_numeric(d["n_whole_blood_cohorts_measured"],
                                  errors="coerce") >= 3],
        "genes measured in >=3 whole-blood cohorts, the set the analysis "
        "actually used"),
}

#: audit label -> workbook sheet name (Excel caps sheet names at 31 chars).
def _sheet_name(label: str) -> str:
    return label.replace("Table ", "T").replace("TS", "S")


def build_workbook() -> tuple[pathlib.Path, list[dict]]:
    """Every table in the audit, main and supplementary, one sheet each."""
    audit = pd.read_csv(OUT / "stage10_figure_table_audit.tsv", sep="	")
    tables = audit[audit["kind"] == "table"]
    path = OUT / "supplementary_tables.xlsx"
    readme, written, seen = [], [], set()
    with pd.ExcelWriter(path, engine="xlsxwriter") as xl:
        for _, r in tables.iterrows():
            label = r["label"]
            sheet = _sheet_name(label)
            if sheet in seen:
                continue
            seen.add(sheet)
            src = ROOT / r["source_file"]
            # Some table assets are summary tables defined inline in the
            # manuscript rather than generated from a data file; the asset
            # audit names the manuscript as their source so they are still
            # hashed and attributed. Those have no tabular form to export, and
            # trying to parse the manuscript as delimited text is how this
            # builder first broke. Skip them, recording the reason.
            if src.suffix not in (".csv", ".tsv", ".gz"):
                readme.append({
                    "Sheet": "(not exported)",
                    "Manuscript label": label,
                    "Placement": r["placement"],
                    "Title": r["title"],
                    "Manuscript section": r["manuscript_section"],
                    "Rows in this sheet": 0,
                    "Rows in the committed source": 0,
                    "Contents": "inline summary table defined in the "
                                "manuscript; no separate data file to export",
                    "Committed source file": r["source_file"],
                    "Source md5": r["md5"],
                    "Generating stage": r["generating_stage"],
                })
                continue
            sep = "	" if src.suffix == ".tsv" else ","
            d = pd.read_csv(src, sep=sep, low_memory=False)
            n_full = len(d)
            note = "complete table"
            if label in _FILTERS:
                fn, desc = _FILTERS[label]
                d = fn(d)
                note = f"filtered: {desc} ({len(d):,} of {n_full:,} rows)"
            d.to_excel(xl, sheet_name=sheet, index=False)
            written.append({"sheet": sheet, "label": label, "rows": len(d)})
            readme.append({
                "Sheet": sheet,
                "Manuscript label": label,
                "Placement": r["placement"],
                "Title": r["title"],
                "Manuscript section": r["manuscript_section"],
                "Rows in this sheet": len(d),
                "Rows in the committed source": n_full,
                "Contents": note,
                "Committed source file": r["source_file"],
                "Source md5": r["md5"],
                "Generating stage": r["generating_stage"],
            })
        pd.DataFrame(readme).to_excel(xl, sheet_name="README", index=False)
        xl.sheets["README"].set_column(0, 10, 42)
    return path, written


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    before = hashlib.md5(BASELINE.read_bytes()).hexdigest()

    docs = [
        (ROOT / "docs/manuscript_revised.md", OUT / "manuscript_revised.docx",
         "Assessing the reproducibility of whole-blood transcriptomic signals in type 2 diabetes"),
        (ROOT / "docs/stage10_response_to_reviewer.md",
         OUT / "response_to_reviewer.docx",
         "Response to the scientific review"),
    ]
    for md, dx, title in docs:
        if not md.is_file():
            raise SystemExit(f"missing source: {md}")
        d = md_to_docx(md, dx, title)
        n_par = len(d.paragraphs)
        n_tbl = len(d.tables)
        print(f"{dx.name}: {n_par} paragraphs, {n_tbl} tables, "
              f"{dx.stat().st_size:,} bytes")

    wb, written = build_workbook()
    print(f"{wb.name}: {len(written)} data sheets + README, "
          f"{wb.stat().st_size:,} bytes")
    for w in written:
        print(f"  {w['sheet']}: {w['rows']:,} rows")

    after = hashlib.md5(BASELINE.read_bytes()).hexdigest()
    if before != after:
        raise SystemExit("FATAL: the baseline manuscript changed on disk")
    print(f"\nbaseline unchanged (md5 {after})")


if __name__ == "__main__":
    main()
