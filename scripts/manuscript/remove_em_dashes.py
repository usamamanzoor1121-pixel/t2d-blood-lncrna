#!/usr/bin/env python3
"""Replace em-dash punctuation in the manuscript sources with ordinary marks.

Em-dashes are used throughout the manuscripts as sentence punctuation. This
replaces each one with the mark its grammar actually calls for, and leaves
alone every dash that is part of a term rather than punctuation.

**Never touched:**

* hyphens in compounds -- "whole-blood", "leave-one-cohort-out",
  "protein-coding", "fixed-effect";
* hyphens in gene and transcript identifiers -- BAIAP2-DT, GABPB1-AS1,
  SIGLEC17P, limma-voom;
* en-dashes in numeric ranges -- 75-98%, 0.011-0.579, 5-6 cohorts; mangling
  these would corrupt reported values;
* en-dashes inside proper nouns and compound relations -- Benjamini-Hochberg,
  case-control, gene-method, motif-gene, where the en-dash is correct
  typography.

**Replacement rules**, applied in order:

1. A *paired* em-dash enclosing an aside that itself contains a comma becomes
   a parenthesis pair, because commas would nest ambiguously.
2. Any other *paired* em-dash becomes a comma pair.
3. A *single* em-dash in a heading or a table cell becomes a colon.
4. A *single* em-dash before a word that cannot start an independent clause
   (a determiner, preposition or relative pronoun) becomes a comma.
5. Any other *single* em-dash becomes a semicolon, which is what an em-dash
   joining two independent clauses stands in for.

The pass runs over the **whole document**, not line by line. That is not a
detail: the sources are hard-wrapped at about 78 characters, so a paired
em-dash routinely straddles a line break. A line-by-line version of this
script saw two unrelated single dashes instead of one pair and produced
"synthesis, a more sensitive estimator than the published criterion; does
return" -- an appositive opened with a comma and closed with a semicolon. Line
wrapping is otherwise preserved exactly; nothing is reflowed.

Run::

    python scripts/manuscript/remove_em_dashes.py --dry-run   # review first
    python scripts/manuscript/remove_em_dashes.py
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

ROOT = Path(__file__).resolve().parents[2]
EM = "—"

TARGETS = [
    "docs/manuscript_revised.md",
    "docs/journal_variants/nargab/overlay.md",
    "docs/journal_variants/scientific_reports/overlay.md",
    "docs/journal_variants/plos_one/overlay.md",
]

#: Words that cannot begin an independent clause, so an em-dash before one of
#: them is joining an appositive or a relative clause rather than two
#: sentences, and a comma is the right mark.
NON_CLAUSE_START = re.compile(
    r"^(?:a|an|the|and|or|but|nor|with|without|from|to|for|of|in|on|at|by|"
    r"as|than|then|which|who|whom|whose|that|those|these|this|not|no|one|two|"
    r"three|four|five|six|seven|eight|nine|ten|both|either|neither|each|"
    r"all|any|some|most|more|less|fewer|again|up|down|over|under|about|"
    r"roughly|almost|nearly|only|just|well|far|too|very|significant\w*|"
    r"distinct\w*|none|precisely|exactly|including|excluding|namely|"
    r"typically|usually|often|sometimes|here|there|multiplies|indistinguishable|"
    r"before|after|reference|true|significant"
    r")\b", re.IGNORECASE)

H = "[ \t]*"          # horizontal space only
NL = r"\n?"           # at most one newline, so paragraphs are never merged


def transform(text: str) -> tuple[str, list[tuple[str, str]]]:
    """Replace em-dash punctuation throughout one document."""
    notes: list[tuple[str, str]] = []

    # ---- paired em-dashes, possibly spanning a line break ----------------
    def pair_sub(m: re.Match) -> str:
        aside = m.group(1)
        flat = " ".join(aside.split())
        if "," in flat or ";" in flat:
            notes.append((f"{EM} {flat} {EM}", f"({flat})"))
            return f" ({aside}) "
        notes.append((f"{EM} {flat} {EM}", f", {flat},"))
        return f", {aside}, "

    # The aside may wrap, but a blank line would mean the two dashes belong to
    # different paragraphs, so it may not contain one.
    pair = re.compile(
        H + EM + H + NL + H
        + r"((?:(?!\n[ \t]*\n)(?!" + EM + r")[\s\S]){3,200}?)"
        + H + NL + H + EM + H)
    text = pair.sub(pair_sub, text)

    # ---- single em-dashes ------------------------------------------------
    def single_sub(m: re.Match) -> str:
        gap, after = m.group(1), m.group(2)
        joiner = "\n" if "\n" in gap else " "
        line_start = text.rfind("\n", 0, m.start()) + 1
        head = text[line_start:m.start()].lstrip()
        if head.startswith("#") or head.startswith("|"):
            mark = ":"
        elif NON_CLAUSE_START.match(after):
            mark = ","
        else:
            mark = ";"
        notes.append((f"{EM} {after}", f"{mark} {after}"))
        return f"{mark}{joiner}{after}"

    text = re.sub("(" + H + NL + H + ")" + EM + H + NL + H + r"(\S+)",
                  single_sub, text)

    # ---- tidy, without ever gluing two words together --------------------
    text = re.sub(r",(\s*),", r",\1", text)
    text = re.sub(r";(\s*),", r";\1", text)
    text = re.sub(r",(\s*);", r";\1", text)
    text = re.sub(r"[ \t]+([,;:])", r"\1", text)
    # A punctuation mark must be followed by space, except before a digit or a
    # closing bracket. Without this guard the pass produced ",and".
    text = re.sub(r"([,;])(?=[^\s\d)\]])", r"\1 ", text)
    text = re.sub(r"\([ \t]+", "(", text)
    text = re.sub(r"[ \t]+\)", ")", text)
    text = re.sub(r"[ \t]+$", "", text, flags=re.M)
    return text, notes


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    total = 0
    for rel in TARGETS:
        p = ROOT / rel
        if not p.is_file():
            print(f"MISSING {rel}")
            return 1
        src = p.read_text(encoding="utf-8")
        new_text, notes = transform(src)
        print(f"\n{'=' * 74}\n{rel}: {len(notes)} em-dash(es)")
        for was, now in notes:
            print(f"    - {was}")
            print(f"    + {now}")
        total += len(notes)
        if not args.dry_run:
            p.write_text(new_text, encoding="utf-8")
            left = new_text.count(EM)
            if left:
                print(f"  WARNING: {left} em-dash(es) remain in {rel}")

    print(f"\n{'=' * 74}\n"
          f"{'would replace' if args.dry_run else 'replaced'} {total} "
          f"em-dash(es) across {len(TARGETS)} documents")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
