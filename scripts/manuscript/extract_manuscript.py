#!/usr/bin/env python3
"""
extract_manuscript.py — read the baseline manuscript into auditable plain text.

THE BASELINE IS FIXED AND NOT GUESSED. Stage 0's technical audit
(`docs/technical_audit.md`) identifies `Manuscript-FINAL (2).docx` as the copy
the author placed in the project and the source of truth; `Manuscript.docx` is
an older superseded draft, gitignored, retained only for diffing. This script
reads the former and never writes to either.

WHY PLAIN TEXT. Stage 10 has to audit every scientific claim against a committed
analysis output. That needs stable paragraph addresses, which the DOCX does not
give you directly. Each paragraph is emitted with an index and its detected
heading, so a claim can be cited as "para 167, section 3.4" and found again.

Numbering note: EndNote citation fields embed large XML blobs inside paragraph
runs. They are stripped from the readable text but their presence is flagged,
because a paragraph carrying a citation field needs different handling when the
revised manuscript is written.

Usage:  python3 scripts/manuscript/extract_manuscript.py
"""
from __future__ import annotations

import re
import zipfile
from pathlib import Path

BASELINE = Path("Manuscript-FINAL (2).docx")
OUT = Path("results/revised/stage10")

#: Headings the manuscript actually uses. A numbered heading must be followed
#: by a letter, otherwise table cells such as "3.5x10^-6" and "1.00" are
#: mistaken for section headings - which they were in the first version of this
#: script, corrupting the address of every claim inside a table.
_SECTION_RE = re.compile(
    r"^(?:(?:\d+(?:\.\d+)?\.?)\s+[A-Za-z]"
    r"|abstract\b|keywords?\b|references?\b|acknowledg|author contribution"
    r"|conflicts? of interest|funding\b|data availability|supplementary)", re.I)


def paragraphs(path: Path = BASELINE) -> list[dict]:
    """Return one record per non-empty paragraph, with index and section."""
    with zipfile.ZipFile(path) as z:
        xml = z.read("word/document.xml").decode("utf-8", "replace")

    # One marker per paragraph, then strip tags.
    xml = re.sub(r"</w:p>", "\n<<<PARA>>>\n", xml)
    # EndNote fields: note their presence, then remove the blob.
    chunks = xml.split("\n<<<PARA>>>\n")

    out, section = [], "(front matter)"
    for i, chunk in enumerate(chunks):
        has_citation = "ADDIN EN.CITE" in chunk or "EndNote" in chunk
        text = re.sub(r"<w:instrText[^>]*>.*?</w:instrText>", " ", chunk,
                      flags=re.S)
        text = re.sub(r"<[^>]+>", "", text)
        text = (text.replace("&amp;", "&").replace("&lt;", "<")
                    .replace("&gt;", ">").replace("&quot;", '"')
                    .replace("&apos;", "'"))
        text = re.sub(r"ADDIN EN\.CITE.*?(?=\s|$)", " ", text)
        text = re.sub(r"\s+", " ", text).strip()
        if not text:
            continue
        if _SECTION_RE.match(text) and len(text) < 120:
            section = text
        out.append({"index": len(out), "section": section, "text": text,
                    "has_citation_field": has_citation,
                    "n_chars": len(text)})
    return out


def main() -> None:
    if not BASELINE.exists():
        raise SystemExit(f"baseline manuscript not found: {BASELINE}")
    OUT.mkdir(parents=True, exist_ok=True)
    paras = paragraphs()

    lines = [f"# Baseline manuscript, extracted verbatim",
             f"",
             f"Source: `{BASELINE}` (Stage 0 identifies this as the source of "
             f"truth; `Manuscript.docx` is a superseded draft).",
             f"Paragraphs: {len(paras)}. This file is read-only reference for "
             f"the Stage 10 claim audit; the DOCX itself is never modified.",
             f""]
    for p in paras:
        flag = "  [citation field]" if p["has_citation_field"] else ""
        lines.append(f"\n## [{p['index']}] ({p['section']}){flag}\n")
        lines.append(p["text"])
    (OUT / "baseline_manuscript_text.md").write_text("\n".join(lines),
                                                     encoding="utf-8")

    import pandas as pd
    pd.DataFrame(paras).to_csv(OUT / "baseline_manuscript_paragraphs.tsv",
                               sep="\t", index=False)

    print(f"baseline: {BASELINE}")
    print(f"paragraphs: {len(paras)}")
    print(f"with citation fields: {sum(p['has_citation_field'] for p in paras)}")
    secs = []
    for p in paras:
        if not secs or secs[-1] != p["section"]:
            secs.append(p["section"])
    print(f"\nsections detected ({len(secs)}):")
    for s in secs:
        print(f"  {s[:90]}")
    print(f"\nwrote -> {OUT}/baseline_manuscript_text.md")


if __name__ == "__main__":
    main()
