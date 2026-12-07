#!/usr/bin/env python3
"""Scan the manuscripts and the public scientific documentation for language that
narrates the study's own development history rather than the study.

A completed paper describes one analysis. It does not describe an earlier version
of itself, a revision of itself, or the process by which it reached its present
form. This script finds the phrasings that do.

What it deliberately does NOT flag:

  * References to the *published literature* this study assesses. Tkachenko et
    al. 2025 is prior work; discussing it, reproducing its scan, and comparing
    against its reported candidates is ordinary science. Only the authors' own
    earlier draft is development history.
  * The word "analysis" or "reanalysis" used for the study as a whole -- this is
    a secondary analysis of public data and says so.
  * Internal audit material under ``results/revised/``, which is a working
    record and is expected to describe the work's own history.
  * A section of a public document that declares itself an internal development
    record (see ``INTERNAL_SECTION``). ``docs/README.md`` has one: it indexes the
    retained process files under a heading that says they are not the study and
    should not be read as such. Describing those files accurately -- including
    the word "revision" -- is the opposite of concealment, so that section is
    scanned-exempt by design rather than reworded.

Run::

    python scripts/manuscript/scan_historical_language.py

Exit code 0 when nothing is flagged, 1 otherwise.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):  # cp1252 consoles choke on the dashes
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

ROOT = Path(__file__).resolve().parents[2]

# (name, pattern). Patterns are case-insensitive and matched against the whole
# document, so a phrase split over two wrapped lines is still found.
PATTERNS: list[tuple[str, str]] = [
    ("original-analysis", r"\bthe original (?:analysis|analyses|manuscript|submission|version|study design|paper|draft)\b"),
    ("original-vs-revised", r"\boriginal[ -](?:vs\.?|versus)[ -]revis\w+"),
    ("the-revision", r"\bthe revision\b|\bthis revision\b|\brevision stage\b|\brevised analysis\b"),
    ("revised-manuscript", r"\bthe revised (?:manuscript|analysis|version|submission)\b"),
    # "the revised synthesis", "the revised published criterion": this study's
    # own work described as a revision of itself. Prior published work is named
    # as published or prior, never as the original or the pre-revision version.
    ("revised-our-own-work", r"\bthe revised \w+"),
    ("original-our-own-work", r"\bthe original (?:null|candidate|synthesis|criterion|"
                              r"result|finding|list|run|promoter|pipeline)s?\b"
                              r"|\bthe one original\b|\boriginally top-ranked\b"),
    ("first-pass", r"\bfirst[ -]pass\b|\bfirst submission\b|\binitial submission\b|\bearlier submission\b"),
    ("previous-version", r"\b(?:previous|earlier|prior|former) (?:version|draft|iteration|submission)\b"),
    ("reproduced-exactly", r"\breproduced exactly\b|\breproduces exactly\b|\bexact reproduction\b"),
    ("re-analysis-of-own", r"\bre-?analys(?:is|es|ed) of the (?:original|previous|earlier|first)\b"),
    ("re-analyses-noun", r"\bseven re-?analyses\b|\bleave-one-out re-?analyses\b"),
    ("stage-numbering", r"\bstage \d+(?:'s)? (?:design|results|manifest|freeze)\b"),
    ("committed-before", r"\bcommitted to version control before\b"),
    ("in-this-revision", r"\bin this revision\b|\bfor this revision\b|\bduring the revision\b"),
    ("we-now", r"\bwe now (?:report|add|include|instead)\b"),
    ("previously-we", r"\bpreviously we\b|\bwe previously (?:reported|found|wrote|claimed)\b"),
    ("response-to-review", r"\bin response to (?:the )?(?:review|reviewer|referee|internal review)\w*"),
    ("pre-submission-review", r"\bpre-?submission review\b|\binternal review\b"),
    ("beyond-the-original", r"\bbeyond the original\b"),
    ("what-changed", r"\bwhat (?:has )?changed (?:from|since|relative to) the\b"),
    ("audit-trail", r"\bchange log\b|\bchangelog\b|\bclaim audit\b|\bvalidation gate\b"),
    ("preregistration-claim", r"\b(?:was|were|is|are)\s+(?:prospectively\s+)?pre-?register\w*"
                              r"|\bpre-?registration\s+(?:number|identifier|id)\b"),
]

# Documents that must read as one completed study.
MANUSCRIPTS = [
    ("canonical", "docs/manuscript_revised.md"),
    ("nargab", "docs/journal_variants/nargab/overlay.md"),
    ("scientific_reports", "docs/journal_variants/scientific_reports/overlay.md"),
    ("plos_one", "docs/journal_variants/plos_one/overlay.md"),
]

# Public scientific documentation: the repository's own account of the science.
PUBLIC_DOCS = [
    "README.md",
    "docs/README.md",
    "docs/research_questions.md",
    "docs/study_design.md",
    "docs/results_summary.md",
    "docs/interpretation_and_limitations.md",
    "docs/analytical_workflow.md",
    "docs/statistical_methods.md",
    "docs/cohorts_and_samples.md",
    "docs/data_availability.md",
    "docs/reproducibility.md",
    "docs/software_environment.md",
]


# A heading that declares the rest of its document an internal development
# record. Content from here to the end of the file is exempt; the manuscripts
# have no such heading, so this only ever applies to the documentation index.
INTERNAL_SECTION = re.compile(
    r"^##+ .*internal development records? [-—] not the study\s*$",
    re.IGNORECASE | re.MULTILINE)


def strip_internal_section(text: str) -> str:
    """Blank out any self-declared internal-record section, keeping line numbers."""
    m = INTERNAL_SECTION.search(text)
    if m is None:
        return text
    head = text[:m.start()]
    tail = text[m.start():]
    return head + re.sub(r"[^\n]", " ", tail)


def scan(text: str) -> list[tuple[str, int, str]]:
    """Return (pattern name, line number, excerpt) for every match."""
    text = strip_internal_section(text)
    hits: list[tuple[str, int, str]] = []
    for name, pat in PATTERNS:
        for m in re.finditer(pat, text, flags=re.IGNORECASE):
            line = text.count("\n", 0, m.start()) + 1
            lo = max(0, m.start() - 70)
            hi = min(len(text), m.end() + 70)
            excerpt = " ".join(text[lo:hi].split())
            hits.append((name, line, excerpt))
    return sorted(hits, key=lambda h: (h[1], h[0]))


def main() -> int:
    findings: list[dict[str, object]] = []
    for label, rel in MANUSCRIPTS:
        path = ROOT / rel
        if not path.exists():
            print(f"MISSING {rel}")
            return 1
        for name, line, excerpt in scan(path.read_text(encoding="utf-8")):
            findings.append(dict(scope="manuscript", document=label, path=rel,
                                 pattern=name, line=line, excerpt=excerpt))
    for rel in PUBLIC_DOCS:
        path = ROOT / rel
        if not path.exists():
            continue
        for name, line, excerpt in scan(path.read_text(encoding="utf-8")):
            findings.append(dict(scope="public_doc", document=rel, path=rel,
                                 pattern=name, line=line, excerpt=excerpt))

    out = ROOT / "results/revised/manuscript_narrative_reconstruction"
    out.mkdir(parents=True, exist_ok=True)
    (out / "historical_language_scan.json").write_text(
        json.dumps(findings, indent=2, ensure_ascii=False), encoding="utf-8")

    by_doc: dict[str, int] = {}
    for f in findings:
        by_doc[str(f["document"])] = by_doc.get(str(f["document"]), 0) + 1
    for doc, n in sorted(by_doc.items()):
        print(f"  {doc}: {n}")
        for f in findings:
            if f["document"] == doc:
                print(f"      [{f['pattern']}] line {f['line']}: {f['excerpt']}")
    n_ms = sum(1 for f in findings if f["scope"] == "manuscript")
    n_doc = sum(1 for f in findings if f["scope"] == "public_doc")
    print(f"\nmanuscripts: {n_ms} flagged | public scientific docs: {n_doc} flagged")
    print(f"TOTAL {len(findings)}")
    return 0 if not findings else 1


if __name__ == "__main__":
    raise SystemExit(main())
