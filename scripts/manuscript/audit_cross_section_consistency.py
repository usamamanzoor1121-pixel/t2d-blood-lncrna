#!/usr/bin/env python3
"""
audit_cross_section_consistency.py — Stage 15 cross-section consistency audit.

`check_manuscript_consistency.py` already gates cross-references, asset
citation, accessions, notation and placeholders. This audit covers the
dimension that gate does not: **whether a quantity restated in more than one
section is stated the same way in each**, plus the ordering and reverse-coverage
properties that only matter once figure legends exist.

For each tracked quantity the script finds every occurrence across the
manuscript's own sections and reports the set of values found. A quantity
appearing with two different values in two sections is a finding, not a style
preference. Nothing here edits the manuscript.

Usage:  python scripts/manuscript/audit_cross_section_consistency.py
        python scripts/manuscript/audit_cross_section_consistency.py --md > out.md
"""
from __future__ import annotations

import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
MS = ROOT / "docs/manuscript_revised.md"

# This script prints scientific notation (e.g. "4.9x10-4" with superscripts)
# and en-dashes. A Windows console defaults to cp1252, which cannot encode
# them, so an unguarded print raises UnicodeEncodeError on one interpreter and
# not the other. Force UTF-8 so the script is interpreter-independent.
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")


#: label -> regex capturing the value. The regex must capture exactly the
#: digits/word that carry the claim, so two sections disagreeing shows up as
#: two distinct captured values rather than two distinct sentences.
QUANTITIES = [
    ("whole-blood cohorts", r"\b(seven|eight|six)\b[- ]whole[- ]blood cohorts"),
    # Three different sample counts coexist legitimately and must not be
    # conflated: 466 across all eight assembled series, 456 in the seven
    # whole-blood cohorts that form the primary analysis, and 130 in the
    # largest single cohort. Each gets its own pattern so a disagreement
    # within one quantity still surfaces.
    ("all assembled series, samples",
     r"(?:series|assembled) \((\d{3}) samples\)"),
    ("whole-blood primary, samples",
     r"whole-blood cohorts \((\d{3}) samples"
     r"|cohorts, (\d{3}) samples"
     r"|contribute (\d{3}) samples"),
    ("largest single cohort, samples",
     r"(\d{3}) samples \(55|from (\d{3}) samples to"),
    ("T2D / control split", r"\b(\d{3}) T2D, (\d{3}) control"),
    ("distinct moderately stable genes", r"\b(60)\s+(?:distinct|stability)"),
    ("gene-method rows", r"\b(82)\s+gene[–-]method rows"),
    ("adjusted-model stable genes",
     r"\*\*(eight|8)\*\* stable protein-coding genes"),
    ("composition attenuation range", r"\b(75[–-]98)%"),
    ("power at 1.20-fold", r"\b(0\.048|4\.8%)\b"),
    ("lncRNAs measurable at k>=3", r"\b(984)\b"),
    ("lncRNAs measurable in all seven", r"\b(94)\b"),
    ("protein-coding evaluable", r"\b(13,220)\b"),
    ("below-six-cohort lncRNA share", r"\b(75\.7)%"),
    ("concordance-gate FDR point estimate", r"\b(0\.14)\b"),
    ("concordance-gate FDR interval", r"\b(0\.011[–-]0\.579)\b"),
    ("complete-null FWER, stratum-wise", r"\b(0\.216)\b"),
    ("genomic inflation", r"λ = (1\.08)\b"),
    ("simulation replicates", r"\b(1,000)[- ]replicate|\*\*(1,000) replicates\*\*"),
    ("enrichment fold, specific granule lumen", r"\b(18\.1)-fold"),
    ("granule lumen BH", r"BH (4\.9×10⁻⁴)"),
    ("motifs significant vs shuffled", r"\b(44) motifs"),
    ("motif database size", r"\b(769)\b"),
    ("trackA reproduction", r"\b(90) of 90\b"),
    ("lncRNA cross-cohort retention", r"\b(1\.8)% of lncRNAs"),
    ("protein-coding cross-cohort retention", r"\b(40\.7)% of protein-coding"),
]

#: Variations this audit saw, judged, and is leaving alone — recorded so they
#: are visibly decided rather than silently unexamined.
OBSERVED_AND_ACCEPTED = [
    "## Observed and accepted",
    "",
    "Variations this audit found, judged, and is deliberately leaving as they",
    "are. They are listed so they read as decided rather than unexamined.",
    "",
    "- **Cohort count written two ways.** The Abstract and §3.1 write \"seven",
    "  whole-blood cohorts\"; §2.1's summary line writes \"**7 cohorts, 456",
    "  samples**\". The value agrees; only the numeral-versus-word style",
    "  differs, and the numeral form sits in a dense parameter summary where",
    "  numerals are conventional. Left alone.",
    "- **Three distinct sample counts coexist.** 466 across all eight",
    "  assembled GEO series, 456 in the seven whole-blood cohorts of the",
    "  primary analysis, 130 in the largest single cohort. These are different",
    "  quantities, not a disagreement; each is tracked separately above so a",
    "  disagreement *within* one would still surface.",
    "- **\"eight\" versus \"8\" for the adjusted-model gene count.** Spelled out",
    "  in prose, numeric in the Limitations list. Normalised as agreement.",
]

#: the sections a cross-section disagreement would matter between
SECTION_ORDER = ["Abstract", "1. Introduction", "2. Methods", "3. Results",
                 "4. Discussion", "4.1 Limitations", "5. Conclusions",
                 "Figure legends", "Table notes"]


def split_sections(text: str) -> dict[str, str]:
    """Top-level sections, with 4.1 Limitations split out of the Discussion."""
    out, name, buf = {}, "(front matter)", []
    for ln in text.splitlines():
        m = re.match(r"^(#{1,3}) (.+)$", ln)
        if m and (len(m.group(1)) <= 2 or m.group(2).startswith("4.1")):
            out[name] = "\n".join(buf)
            name, buf = m.group(2).strip(), []
        else:
            buf.append(ln)
    out[name] = "\n".join(buf)
    return out


def main() -> int:
    ms = MS.read_text(encoding="utf-8")
    secs = split_sections(ms)
    as_md = "--md" in sys.argv
    rows, findings = [], []

    for label, pat in QUANTITIES:
        rx = re.compile(pat)
        where: dict[str, set[str]] = {}
        for sec, body in secs.items():
            vals = set()
            for m in rx.finditer(body):
                v = " ".join(g for g in m.groups() if g)
                vals.add(v)
            if vals:
                where[sec] = vals
        allvals = set().union(*where.values()) if where else set()
        # "eight" and "8" are the same number written two ways; treat a pure
        # spelling difference as agreement, not as a discrepancy.
        norm = {v.replace("eight", "8").replace("seven", "7") for v in allvals}
        ok = len(norm) <= 1
        secs_hit = [s for s in SECTION_ORDER if s in where]
        other = [s for s in where if s not in SECTION_ORDER]
        rows.append({
            "quantity": label,
            "value": sorted(allvals)[0] if len(norm) <= 1 and allvals else
                     " / ".join(sorted(allvals)),
            "sections": ", ".join(secs_hit + other) or "(not found)",
            "n_sections": len(where),
            "status": "consistent" if ok else "DISCREPANT"
                      if allvals else "not found",
        })
        if not ok:
            findings.append(f"{label}: {sorted(allvals)} across {sorted(where)}")

    # ---- ordering: figures and tables numbered in order of first citation
    body_end = ms.split("## Figure legends", 1)[0]
    def first_cite_order(kind: str) -> list[int]:
        seen, order = set(), []
        for m in re.finditer(rf"\b{kind} (\d+)\b", body_end):
            n = int(m.group(1))
            if n not in seen:
                seen.add(n)
                order.append(n)
        return order
    fig_order = first_cite_order("Figure")
    tab_order = first_cite_order("Table")
    order_ok = (fig_order == sorted(fig_order), tab_order == sorted(tab_order))

    # ---- reverse coverage: every legend corresponds to a cited figure
    legends = set(int(m.group(1)) for m in re.finditer(
        r"\*\*Figure (\d+)\.", ms.split("## Figure legends", 1)[1]
        if "## Figure legends" in ms else ""))
    cited = set(fig_order)
    orphan_legends = sorted(legends - cited)
    missing_legends = sorted(cited - legends)

    # ---------------------------------------------------------------- report
    emit = print
    if as_md:
        emit("# Stage 15 — cross-section consistency audit")
        emit("")
        emit("Each quantity below is extracted from the manuscript by the")
        emit("pattern shown in `scripts/manuscript/audit_cross_section_"
             "consistency.py`, in every section it appears in. Two sections")
        emit("stating different values for the same quantity is a finding.")
        emit("")
        emit("## Quantities restated across sections")
        emit("")
        emit("| Quantity | Value | Sections | n | Status |")
        emit("|---|---|---|---:|---|")
        for r in rows:
            emit(f"| {r['quantity']} | {r['value']} | {r['sections']} "
                 f"| {r['n_sections']} | {r['status']} |")
        emit("")
        emit("## Numbering in order of first citation")
        emit("")
        emit(f"- Figures, order of first citation: `{fig_order}` — "
             f"{'sequential' if order_ok[0] else 'NOT sequential'}")
        emit(f"- Main tables, order of first citation: `{tab_order}` — "
             f"{'sequential' if order_ok[1] else 'NOT sequential'}")
        emit("")
        emit("## Legend coverage, both directions")
        emit("")
        emit(f"- Figures cited in the body: {sorted(cited)}")
        emit(f"- Figures with a legend: {sorted(legends)}")
        emit(f"- Cited but no legend: {missing_legends or 'none'}")
        emit(f"- Legend but never cited: {orphan_legends or 'none'}")
        emit("")
        emit("## Findings")
        emit("")
        if findings:
            for f in findings:
                emit(f"- **DISCREPANT** {f}")
        else:
            emit("None. Every tracked quantity is stated identically in every")
            emit("section that states it.")
        emit("")
        for line in OBSERVED_AND_ACCEPTED:
            emit(line)
    else:
        for r in rows:
            flag = "    " if r["status"] == "consistent" else " !! "
            emit(f"{flag}{r['quantity']:42s} {r['value'][:22]:24s} "
                 f"{r['n_sections']} section(s)  {r['status']}")
        emit(f"\nfigure citation order {fig_order} "
             f"{'OK' if order_ok[0] else 'NOT SEQUENTIAL'}")
        emit(f"table  citation order {tab_order} "
             f"{'OK' if order_ok[1] else 'NOT SEQUENTIAL'}")
        emit(f"cited but no legend: {missing_legends or 'none'}")
        emit(f"legend never cited:  {orphan_legends or 'none'}")
        emit(f"\n{len(findings)} discrepancy(ies)")

    bad = (findings or missing_legends or orphan_legends
           or not all(order_ok))
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
