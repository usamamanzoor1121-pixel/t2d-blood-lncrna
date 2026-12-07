#!/usr/bin/env python3
"""
stage15_legend_audit.py - measure each main-text figure legend against eight
standalone-completeness criteria, and write the audit CSV.

A legend is "standalone" when a reader who sees only the figure and its legend
can tell what was plotted, on how many samples, under what test, what any
interval means, and whether the result is confirmatory or exploratory. Each
criterion below is decided by a stated pattern over the legend's own text, so
the result is reproducible and the reasoning is inspectable - not an opinion
recorded as a verdict.
"""
import csv
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
MS = (ROOT / "docs/manuscript_revised.md").read_text(encoding="utf-8")
AUDIT = ROOT / "results/revised/stage10/stage10_figure_table_audit.tsv"
OUT = ROOT / "results/revised/stage15/stage15_figure_legend_audit.csv"

# This script prints scientific notation (e.g. "4.9x10-4" with superscripts)
# and en-dashes. A Windows console defaults to cp1252, which cannot encode
# them, so an unguarded print raises UnicodeEncodeError on one interpreter and
# not the other. Force UTF-8 so the script is interpreter-independent.
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")


# ---------------------------------------------------------------- legends
block = MS.split("## Figure legends", 1)
assert len(block) == 2, "no figure-legends section"
body = block[1].split("## Table notes", 1)[0]
legends = {}
for m in re.finditer(r"\*\*(Figure (\d+))\.(.*?)\*\*(.*?)(?=\n\n\*\*Figure |\Z)",
                     body, re.S):
    legends[m.group(1)] = {
        "title": m.group(3).strip(),
        "text": (m.group(3) + m.group(4)).strip(),
    }

# ---------------------------------------------------------------- assets
assets = {}
with AUDIT.open(encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["kind"] == "figure" and r["placement"] == "main":
            assets[r["label"]] = r

# ---------------------------------------------------------------- criteria
#: name -> (pattern, what it establishes). Patterns are deliberately literal.
CRITERIA = [
    ("title_sentence",
     lambda t, L: bool(L["title"]) and len(L["title"].split()) >= 4,
     "a bold title sentence stating the point of the panel"),
    # Panel words appear both capitalised ("Left: ...") and parenthesised
    # lowercase ("(left)"), so this is case-insensitive.
    ("what_is_plotted",
     lambda t, L: bool(re.search(r"\b(left|right|axis|plotted by|as a function"
                                 r" of|number of|percentage|against)\b", t,
                                 re.I)),
     "the quantity on each axis or in each panel is named"),
    # The n is written several legitimate ways: a bare numeral before the noun
    # ("456 samples"), a hyphenated compound ("1,000-replicate"), a numeral
    # with a qualifier in between ("15,096 evaluable genes"), a spelled-out
    # count ("Seven whole-blood cohorts"), or "of <total>" ("of 769 tested").
    ("sample_size_or_n",
     lambda t, L: bool(re.search(
         r"(\d[\d,]*[-\s]+(?:\w+[-\s]+){0,2}(?:samples?|cohorts?|replicates?|"
         r"replicate|genes?|promoters?|motifs?)"
         r"|\b(?:seven|four|two|nine)\b[-\s]\w*[-\s]?(?:cohorts?|genes?)"
         r"|\bof \d[\d,]*\b)", t, re.I)),
     "the n the panel rests on is stated"),
    # A legend may name its test outright, declare itself descriptive, or
    # inherit both from a named sibling figure ("Same ... as Figure 4").
    ("test_or_descriptive",
     lambda t, L: bool(re.search(r"(hypergeometric|Benjamini|Monte-Carlo|"
                                 r"Poisson-binomial|no statistical test|"
                                 r"Descriptive|significance (?:is )?"
                                 r"assessed|significance at|"
                                 r"[Ss]ame .*? as Figure \d)", t, re.S)),
     "the statistical test is named, the panel is declared descriptive, or "
     "both are inherited from an explicitly named sibling figure"),
    ("interval_defined",
     lambda t, L: ("confidence interval" in t or "Monte-Carlo interval" in t
                   or "95%" in t
                   or not re.search(r"\b(bars|interval|error)\b", t)),
     "any interval or error bar shown is defined (vacuously true if none)"),
    ("abbreviations_expanded",
     lambda t, L: all(
         (ab not in t) or (exp in t) for ab, exp in
         [("BH", "Benjamini"), ("FWER", "family-wise")]),
     "non-obvious abbreviations are expanded in the legend itself"),
    ("evidential_status",
     lambda t, L: bool(re.search(r"(Confirmatory|Exploratory|Descriptive|"
                                 r"Simulated)", t)),
     "the legend says whether the panel is confirmatory, exploratory, "
     "descriptive or simulated"),
    ("source_named",
     lambda t, L: "Source" in t and ("results/" in t or "as Figure" in t),
     "the committed file the panel was drawn from is named"),
]

rows, failures = [], 0
for i in range(1, 8):
    lab = f"Figure {i}"
    L = legends.get(lab)
    a = assets.get(lab, {})
    rec = {
        "label": lab,
        "manuscript_section": a.get("manuscript_section", ""),
        "source_file": a.get("source_file", ""),
        "source_exists": a.get("exists", ""),
        "source_md5": a.get("md5", ""),
        "legend_present": "yes" if L else "no",
        "legend_words": len(L["text"].split()) if L else 0,
    }
    if L:
        for name, fn, _ in CRITERIA:
            ok = fn(L["text"], L)
            rec[name] = "pass" if ok else "FAIL"
            if not ok:
                failures += 1
    else:
        for name, _, _ in CRITERIA:
            rec[name] = "n/a"
        failures += len(CRITERIA)
    rec["result"] = ("standalone"
                     if L and all(rec[n] == "pass" for n, _, _ in CRITERIA)
                     else "incomplete")
    rows.append(rec)

OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open("w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

print(f"wrote {OUT.name}: {len(rows)} figures, {failures} criterion failures")
for r in rows:
    bad = [n for n, _, _ in CRITERIA if r[n] == "FAIL"]
    print(f"  {r['label']}: {r['result']:12s} {r['legend_words']:>4} words"
          + (f"  failing: {bad}" if bad else ""))
print("\nCriteria:")
for name, _, why in CRITERIA:
    print(f"  {name:24s} {why}")
