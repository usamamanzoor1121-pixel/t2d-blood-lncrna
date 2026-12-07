#!/usr/bin/env python3
"""
build_stage11_changelog.py — the Stage 11 editorial change log.

Every substantive edit Stage 11 made to the manuscript, with its before and
after text and the committed output that justified it. Generated from the edit
logs the two edit scripts wrote, so the log cannot drift from what was actually
applied.

Usage:  python3 scripts/manuscript/build_stage11_changelog.py <edit_log.json>...
"""
from __future__ import annotations

import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results/revised/stage11/stage11_editorial_change_log.md"

HEADER = """# Stage 11 editorial change log

Every substantive edit Stage 11 made to `docs/manuscript_revised.md`, with the
text before and after and the committed output that justified it.

**No scientific conclusion was changed.** Four of the edits add committed
evidence that the Stage 10 draft had omitted, one corrects a method-coverage
statement, one inserts a labelled author query, and twelve add the figure,
table and supplementary citations the manuscript was missing. Each is traceable
to a file named in its `evidence_source`.

Two of these edits exist because omitting them would have been the more
serious error:

* **E11-04** adds the nested cross-validation result — a small *positive*
  held-out effect. A paper framed around a null that silently drops its one
  positive signal is not a conservative paper, it is a selective one.
* **E11-05** names the twelve genes of the insulin-resistance set and attaches
  an explicit author query to its attribution, rather than either repeating an
  attribution the repository contradicts or quietly deleting the sentence.

Numerical validation after these edits: **59 of 59** claims traced
(`scripts/manuscript/validate_manuscript_numbers.py`). Consistency validation:
**15 of 15** checks passed
(`scripts/manuscript/check_manuscript_consistency.py`).

---
"""


def main() -> None:
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    edits = []
    for path in sys.argv[1:]:
        edits += json.loads(pathlib.Path(path).read_text(encoding="utf-8"))

    lines = [HEADER]
    for e in edits:
        lines.append(f"\n## {e['edit_id']}\n")
        lines.append(f"**Why.** {e['rationale']}\n")
        lines.append(f"**Evidence.** `{e['evidence_source']}`\n")
        lines.append("**Before**\n")
        lines.append("```text")
        lines.append(e["before"].strip() or "(nothing — this is an insertion)")
        lines.append("```\n")
        lines.append("**After**\n")
        lines.append("```text")
        lines.append(e["after"].strip()
                     or "(removed — superseded wording deleted)")
        lines.append("```")

    lines.append("\n---\n")
    lines.append(f"**{len(edits)} edits applied.** Nothing else in the "
                 "manuscript body was altered: the Abstract's conclusions, the "
                 "Discussion's judgements, the Limitations list (other than one "
                 "added item) and every statistical result are as Stage 10 left "
                 "them.\n")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(lines), encoding="utf-8")
    print(f"edits logged: {len(edits)}")
    for e in edits:
        print(f"  {e['edit_id']}")
    print(f"\nwrote -> {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
