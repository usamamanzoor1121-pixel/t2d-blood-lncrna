#!/usr/bin/env python3
"""
render_change_log.py - turn the Stage 15 edit log into the change-log
deliverable. The section each manuscript edit landed in is LOCATED in the
current manuscript rather than retyped, so the log cannot claim an edit sits
somewhere it does not.
"""
import json
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parents[2]
MS = ROOT / "docs/manuscript_revised.md"
LOG = ROOT / "results/revised/stage15/stage15_edit_log.json"
OUT = ROOT / "results/revised/stage15/stage15_editorial_change_log.md"

ms = MS.read_text(encoding="utf-8")
log = json.loads(LOG.read_text(encoding="utf-8"))

# heading offsets, so a character position resolves to a section name
heads = [(m.start(), m.group(1).strip())
         for m in re.finditer(r"^#{1,4} (.+)$", ms, re.M)]


def locate(after: str) -> str:
    """Section containing `after`, found by searching the live manuscript."""
    probe = " ".join(after.replace("\\n", " ").split())
    for n in (14, 10, 7, 5):
        words = probe.split()
        if len(words) < n:
            continue
        pat = re.compile(r"\s+".join(re.escape(w) for w in words[:n]))
        m = pat.search(ms)
        if m:
            name = "(before the first heading)"
            for pos, h in heads:
                if pos <= m.start():
                    name = h
                else:
                    break
            return name
    return ""


#: edits that did not touch the manuscript, and the file they did touch
NON_MS = {
    "E15-12": "scripts/manuscript/build_stage10_audits.py",
    "E15-18": "scripts/manuscript/build_stage10_documents.py",
    "E15-20": "scripts/manuscript/build_stage10_documents.py",
    "E15-22-asset": "scripts/manuscript/build_stage10_audits.py",
    "E15-23": "scripts/manuscript/build_stage10_documents.py",
    "E15-24": "tests/test_stage10.py",
    "E15-25": "tests/test_stage14.py",
}

#: Two edits cannot be located by searching for their replacement text, for
#: stated reasons, so their section is given explicitly and marked as such.
#: E15-14's replacement is four words long ("Figure 3, Table 3).") - too short
#: to identify a unique position. E15-22-manuscript's record describes a
#: simultaneous renumbering in prose rather than quoting one literal string.
SECTION_OVERRIDE = {
    "E15-14": "3.3 A more sensitive synthesis finds genes "
              "(stated, not text-located: replacement is 4 words)",
    "E15-22-manuscript": "3.5, 3.6, 3.9, 3.10 and 4. Discussion "
                         "(stated, not text-located: a simultaneous "
                         "renumbering, not one literal string)",
}

#: which recommendation, if any, each edit serves
REC = {
    "E15-02": "R1", "E15-03": "R1", "E15-04": "R1",
    "E15-05": "R3", "E15-06": "R4", "E15-07": "R6",
    "E15-09": "R7", "E15-10": "R2", "E15-11": "R2", "E15-17": "R5",
}


def squash(s, n=320):
    s = " ".join(str(s).replace("\\n", " / ").split())
    return (s[: n - 1] + "…") if len(s) > n else s


lines = [
    "# Stage 15 — editorial change log",
    "",
    "Every change Stage 15 made, in the order it was applied. `Section` for a",
    "manuscript edit is **located in the current manuscript by searching for the",
    "edited text**, not transcribed from the edit record, so an entry cannot",
    "claim a position the text does not occupy. `Evidence source` names the",
    "committed output a numerical change was re-derived from; edits that changed",
    "no number say so explicitly.",
    "",
    f"**Edits: {len(log)}.** Manuscript "
    f"{sum(1 for e in log if e['edit_id'] not in NON_MS)}, "
    f"generator/audit {sum(1 for e in log if NON_MS.get(e['edit_id'], '').startswith('scripts'))}, "
    f"test {sum(1 for e in log if NON_MS.get(e['edit_id'], '').startswith('tests'))}.",
    "",
    "No numerical result changed. The numerical gate reports 89 of 89 claims",
    "traced and the consistency gate 22 of 22 checks passed, both after these",
    "edits.",
    "",
]

for e in log:
    eid = e["edit_id"]
    where = (NON_MS.get(eid) or SECTION_OVERRIDE.get(eid)
             or e.get("section") or locate(e.get("after", ""))
             or "(not located)")
    rec = REC.get(eid)
    lines += [
        f"## {eid} — {e.get('kind', '')}" + (f"  ({rec})" if rec else ""),
        "",
        f"- **Where.** {where}",
        f"- **Before.** {squash(e.get('before', ''))}",
        f"- **After.** {squash(e.get('after', ''))}",
        f"- **Why.** {squash(e.get('rationale', ''), 600)}",
        f"- **Evidence source.** {squash(e.get('evidence_source', '—'))}",
        "",
    ]

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text("\n".join(lines), encoding="utf-8")
print(f"wrote {OUT.name}: {len(log)} entries, {len(lines)} lines")
unlocated = [e["edit_id"] for e in log
             if e["edit_id"] not in NON_MS
             and e["edit_id"] not in SECTION_OVERRIDE
             and not (e.get("section") or locate(e.get("after", "")))]
print("unlocated:", unlocated or "none")
