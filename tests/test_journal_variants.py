#!/usr/bin/env python3
"""
test_journal_variants.py — assertions for the journal-specific manuscripts.

The risk these guard against is specific. Producing several versions of one
paper is exactly how versions drift apart: a number gets rounded differently in
one abstract, a limitation gets dropped to fit a word limit, a conclusion gets
firmed up to suit a journal's taste for novelty. These assertions make each of
those a build failure.

  1. Every variant exists as a complete submission set.
  2. The SHARED content is identical across variants and to the canonical
     manuscript - Methods, Results, figure legends, table notes, references.
  3. Every variant traces all 87 numerical claims.
  4. Every variant respects the limits verified from its journal's own
     author guidelines.
  5. All 15 limitations survive in every variant.
  6. No conclusion is stronger in any variant than in the canonical.
  7. No overclaim removed by an earlier stage reappears in any variant.
  8. Section order and numbering match what each journal requires.
  9. Nothing claims the analysis code is public, and the author decisions
     are still flagged as open.
 10. No manuscript, and no public scientific document, narrates the study's
     own revision history.

Run:  python tests/test_journal_variants.py
"""
from __future__ import annotations

import pathlib
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
CANON = ROOT / "docs/manuscript_revised.md"
OUT = ROOT / "results/revised/manuscript_reconstruction"
GATE = ROOT / "scripts/manuscript/validate_manuscript_numbers.py"

VARIANTS = {
    "nargab": dict(
        name="NAR Genomics and Bioinformatics",
        order=["1. Introduction", "2. Methods", "3. Results", "4. Discussion",
               "5. Conclusions"],
        limits={}),
    "scientific_reports": dict(
        name="Scientific Reports",
        order=["1. Introduction", "2. Results", "3. Discussion", "4. Methods"],
        limits={"title_words": 20, "abstract_words": 200,
                "main_text_words": 4500}),
    "plos_one": dict(
        name="PLOS ONE",
        order=["1. Introduction", "2. Materials and Methods", "3. Results",
               "4. Discussion", "5. Conclusions"],
        limits={"title_chars": 250, "abstract_words": 300}),
}

failures: list[str] = []


def check(cond: bool, msg: str) -> None:
    print(f"  [{'PASS' if cond else 'FAIL'}] {msg}")
    if not cond:
        failures.append(msg)


def norm(t: str) -> str:
    t = t.replace("−", "-").replace("–", "-").replace("—", "-")
    # A block-quote marker ends up mid-sentence once whitespace collapses, and
    # the builder's "---" separators are structure, not content.
    t = re.sub(r"(?m)^\s*>\s?", "", t)
    t = re.sub(r"(?m)^\s*---\s*$", "", t)
    return re.sub(r"\s+", " ", t).strip()


def strip_numbering(t: str) -> str:
    """Remove section numbers so a reordered variant compares equal."""
    t = re.sub(r"§\d+\.\d+", "§S", t)
    t = re.sub(r"(?m)^#{2,3} \d+(\.\d+)? ", "## ", t)
    return norm(t)


def sections(text: str) -> dict[str, str]:
    out, name, buf = {}, "(front)", []
    for ln in text.splitlines():
        m = re.match(r"^## (.+)$", ln)
        if m:
            out[name] = "\n".join(buf).strip()
            name, buf = m.group(1).strip(), []
        else:
            buf.append(ln)
    out[name] = "\n".join(buf).strip()
    return out


canon_raw = CANON.read_text(encoding="utf-8")
canon = sections(canon_raw)
canon_lim = canon_raw.split("### 4.1 Limitations", 1)[1].split("\n---", 1)[0]
LIMITATIONS = [norm(m) for m in
               re.findall(r"(?m)^\d+\. \*\*(.+?)\*\*", canon_lim, re.S)]

docs: dict[str, str] = {}

# ===========================================================================
print("\n1. Every variant is a complete submission set")
# ===========================================================================
check(len(LIMITATIONS) == 15,
      f"the canonical manuscript has 15 limitation items ({len(LIMITATIONS)})")
for slug, v in VARIANTS.items():
    d = OUT / slug
    md = d / f"manuscript_{slug}.md"
    check(md.is_file(), f"{slug}: manuscript markdown exists")
    check((d / f"manuscript_{slug}.docx").is_file(), f"{slug}: DOCX exists")
    check((d / "README.md").is_file(), f"{slug}: README exists")
    check((d / "supplementary/supplementary_tables.xlsx").is_file(),
          f"{slug}: supplementary workbook present")
    figs = list((d / "figures").rglob("*.png")) if (d / "figures").is_dir() \
        else []
    check(len(figs) == 31, f"{slug}: 31 figures present ({len(figs)})")
    check(len(list((d / "figures/main").glob("*.png"))) == 7
          if (d / "figures/main").is_dir() else False,
          f"{slug}: 7 main figures present")
    if md.is_file():
        docs[slug] = md.read_text(encoding="utf-8")

# ===========================================================================
print("\n2. Shared content is identical across variants")
# ===========================================================================
# These sections are carried through verbatim, so a difference means the
# builder leaked journal-specific text into shared content.
for name, canon_key in [("Results", "3. Results"),
                        ("Figure legends", "Figure legends"),
                        ("Table notes", "Table notes"),
                        ("References", "References")]:
    ref = strip_numbering(canon[canon_key])
    for slug in docs:
        s = sections(docs[slug])
        key = next((k for k in s if k.endswith(name)
                    or k == canon_key or name in k), None)
        got = strip_numbering(s.get(key, "")) if key else ""
        check(got == ref, f"{slug}: {name} is identical to the canonical")

methods_ref = strip_numbering(canon["2. Methods"])
for slug in docs:
    s = sections(docs[slug])
    key = next((k for k in s if k.endswith("Methods")), None)
    check(strip_numbering(s.get(key, "")) == methods_ref,
          f"{slug}: Methods is identical to the canonical")

# ===========================================================================
print("\n3. Every variant traces all 87 numerical claims")
# ===========================================================================
for slug in docs:
    md = OUT / slug / f"manuscript_{slug}.md"
    r = subprocess.run([sys.executable, str(GATE), "--manuscript", str(md)],
                       cwd=ROOT, capture_output=True, text=True)
    # 87, not 89. Two checks were retired when the manuscript stopped
    # reporting a comparison against the authors' own earlier analysis; see
    # the retirement note in validate_manuscript_numbers.py. Nothing about the
    # data changed and no scientific claim lost its check.
    ok = r.returncode == 0 and "87 of 87" in r.stdout
    check(ok, f"{slug}: numerical gate reports 87 of 87")

# ===========================================================================
print("\n4. Journal limits verified from official guidelines are respected")
# ===========================================================================
for slug, v in VARIANTS.items():
    if slug not in docs:
        continue
    s = sections(docs[slug])
    title = norm(docs[slug].split("\n", 1)[0].lstrip("# "))
    abstract = re.split(r"\*\*Keywords:\*\*", s.get("Abstract", ""))[0]
    main = sum(len(" ".join(
        l for l in s.get(k, "").splitlines()
        if not l.strip().startswith("|") and not l.strip().startswith(">")
    ).split()) for k in s if re.match(
        r"^\d+\. (Introduction|Results|Discussion|Conclusions)$", k))
    meas = {"title_words": len(title.split()), "title_chars": len(title),
            "abstract_words": len(norm(abstract).split()),
            "main_text_words": main}
    for k, limit in v["limits"].items():
        check(meas[k] <= limit,
              f"{slug}: {k} = {meas[k]}, limit {limit}")
    if not v["limits"]:
        check(True, f"{slug}: no limit is published by this journal, "
                    f"none enforced (title {meas['title_words']} words, "
                    f"abstract {meas['abstract_words']} words)")

# ===========================================================================
print("\n5. All 15 limitations survive in every variant")
# ===========================================================================
for slug in docs:
    t = norm(docs[slug])
    missing = [i for i in LIMITATIONS if i not in t]
    check(not missing, f"{slug}: all 15 limitations present"
          + (f" (missing {missing[:2]})" if missing else ""))

# ===========================================================================
print("\n6. No conclusion is stronger than the canonical")
# ===========================================================================
# Each variant must still carry the hedged core claim, and must not contain
# the firmer phrasings an earlier stage removed.
for slug in docs:
    t = norm(docs[slug])
    check("do not establish a robust, independently replicated lncRNA" in t
          or "do not establish a reproducible whole-blood lncRNA" in t,
          f"{slug}: keeps the hedged central claim")
    check("limited by testability" in t or "closer to unanswered" in t,
          f"{slug}: frames the lncRNA result as testability, not absence")
    for banned, why in [
        ("demonstrates that lncRNAs are not", "asserts biological absence"),
        ("proves", "claims proof"),
        ("we identify a biomarker", "claims a biomarker"),
        ("novel biomarker signature", "claims a novel signature"),
        ("confirms independent replication", "claims replication"),
    ]:
        check(banned not in t.lower(), f"{slug}: does not {why}")

# ===========================================================================
print("\n7. Overclaims removed by earlier stages do not reappear")
# ===========================================================================
for slug in docs:
    t = norm(docs[slug])
    check("only replication criterion with acceptable" not in t,
          f"{slug}: concordance gate not called the only acceptable criterion")
    check("not independent replication" in t,
          f"{slug}: granule result still denied as independent replication")
    check(not re.search(r"λ = 1\.08[^.]{0,80}(controls?|demonstrat)"
                        r"[^.]{0,40}(false[- ]discovery|FDR)", t),
          f"{slug}: lambda not presented as demonstrating FDR control")
    check("xCell" in t and "not absolute fractions" in t,
          f"{slug}: xCell scores still not called absolute fractions")
    check("TXNIP" in t, f"{slug}: failed TXNIP positive control retained")
    check("0.011-0.579" in t,
          f"{slug}: the concordance-gate FDR interval is retained")

# ===========================================================================
print("\n8. Section order and numbering match the journal's requirement")
# ===========================================================================
for slug, v in VARIANTS.items():
    if slug not in docs:
        continue
    got = [m.group(1).strip() for m in
           re.finditer(r"(?m)^## (\d+\. .+)$", docs[slug])]
    check(got == v["order"], f"{slug}: section order is {v['order']}"
          + (f" (got {got})" if got != v["order"] else ""))
    nums = [int(g.split(".")[0]) for g in got]
    check(nums == sorted(set(nums)) and len(nums) == len(set(nums)),
          f"{slug}: section numbers are unique and ascending {nums}")

# ===========================================================================
print("\n9. Release status and author decisions are still flagged as open")
# ===========================================================================
for slug in docs:
    t = norm(docs[slug])
    check("AUTHOR ACTION REQUIRED BEFORE SUBMISSION" in t,
          f"{slug}: the code/data release action is flagged")
    check("are not yet in the public repository" in t
          or "is not yet in the public repository" in t
          or "not yet in that public repository" in t,
          f"{slug}: states plainly that the code is not yet public")
    # Accepts the colon form the manuscripts now use, and still accepts the
    # older dash forms, so the check is about the query being present rather
    # than about dash typography.
    check("AUTHOR QUERY: AD-02" in t or "AUTHOR QUERY - AD-02" in t
          or "AUTHOR QUERY — AD-02" in norm(docs[slug]),
          f"{slug}: the AD-02 authorship query is still present")
    check("not** presented as the final disclosure" in t
          or "not presented as the final disclosure" in t,
          f"{slug}: the AI-use disclosure is marked non-final")
    check("NOT SUBMITTED" in (OUT / slug / "README.md")
          .read_text(encoding="utf-8"),
          f"{slug}: README states the set is not submitted")

# ===========================================================================
print("\n10. No manuscript narrates its own revision history")
# ===========================================================================
# This check is the inverse of a presence check, deliberately. The
# original-versus-revised commentary that once ran through the Methods,
# Results and declarations was removed outright rather than reworded, so the
# standing requirement is that it has not crept back -- into the canonical
# manuscript, into any overlay, or into the public scientific documentation.
scan = subprocess.run(
    [sys.executable, str(ROOT / "scripts/manuscript/scan_historical_language.py")],
    cwd=ROOT, capture_output=True, text=True)
_tot = [l for l in scan.stdout.splitlines() if l.startswith("TOTAL")]
check(scan.returncode == 0,
      f"historical-language scan is clean ({(_tot or ['TOTAL ?'])[0].strip()})")
if scan.returncode != 0:
    print(scan.stdout)

# The other half of the same requirement: removing the commentary must not have
# cost a qualification. All seventeen named facts must still hold everywhere.
facts = subprocess.run(
    [sys.executable, str(ROOT / "scripts/manuscript/check_preserved_facts.py")],
    cwd=ROOT, capture_output=True, text=True)
check(facts.returncode == 0,
      "all 17 named scientific facts hold in all four manuscripts")
if facts.returncode != 0:
    print(facts.stdout)

# ===========================================================================
print("\n" + "=" * 74)
if failures:
    print(f"{len(failures)} journal-variant check(s) FAILED:")
    for f in failures:
        print(f"  - {f}")
    sys.exit(1)
print("All journal-variant checks passed.")
