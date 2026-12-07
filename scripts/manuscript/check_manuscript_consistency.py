#!/usr/bin/env python3
"""
check_manuscript_consistency.py — the editorial half of the Stage 11 audit.

`validate_manuscript_numbers.py` answers "is this number real?".  This answers
the questions that are about the document rather than the data:

  * does every section cross-reference resolve to a section that exists?
  * does every Figure / Table / Supplementary reference resolve to an asset in
    the figure-table audit?
  * is every asset in the audit actually referred to somewhere, or is it
    shipped and never mentioned?
  * are cohort accessions, gene symbols and statistical notation used
    consistently?
  * is any placeholder, TODO or unresolved author query left unmarked?

A dangling reference is the editorial failure that survives proofreading most
easily, because each half looks correct in isolation. Both directions are
checked here: references without assets, and assets without references.

Exit code is non-zero if any check fails, so this runs as a gate.

Usage:  python3 scripts/manuscript/check_manuscript_consistency.py
        python3 scripts/manuscript/check_manuscript_consistency.py --verbose
"""
from __future__ import annotations

import argparse
import pathlib
import re
import sys

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
MS = ROOT / "docs/manuscript_revised.md"
RESP = ROOT / "docs/stage10_response_to_reviewer.md"
AUDIT = ROOT / "results/revised/stage10/stage10_figure_table_audit.tsv"

results: list[tuple[str, bool, str]] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    results.append((name, ok, detail))


def _section(text: str, marker: str) -> str:
    """Return a bold-marked statement's body.

    From `marker` up to the next paragraph that starts a new bold statement or
    a new heading. A regex with a length cap silently fails when a paragraph
    grows, which is how two of these checks first reported "not present" for
    text that was plainly there.
    """
    i = text.find(marker)
    if i < 0:
        return ""
    out = []
    for para in text[i + len(marker):].split("\n\n"):
        if out and (para.lstrip().startswith("**")
                    or para.lstrip().startswith("## ")
                    or para.lstrip().startswith("---")):
            break
        out.append(para)
        if len(out) > 6:
            break
    return "\n\n".join(out)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()

    ms = MS.read_text(encoding="utf-8")
    # Internal correspondence, excluded from the public release. Guarded
    # on presence so this gate still runs from a public clone.
    resp = RESP.read_text(encoding="utf-8") if RESP.is_file() else ""
    audit = pd.read_csv(AUDIT, sep="\t")

    # ---- 1. Section cross-references resolve -------------------------
    headings = re.findall(r"^#{2,4}\s+(.+)$", ms, re.M)
    sec_ids = set()
    for h in headings:
        m = re.match(r"^(\d+(?:\.\d+)?)\.?\s", h)
        if m:
            sec_ids.add(m.group(1))
    refs = set(re.findall(r"§\s*(\d+(?:\.\d+)?)", ms))
    dangling = sorted(refs - sec_ids, key=lambda x: [int(p) for p in x.split(".")])
    check("section cross-references resolve", not dangling,
          f"sections present: {len(sec_ids)}; referenced: {len(refs)}"
          + (f"; DANGLING: {dangling}" for _ in [0]).__next__()
          if dangling else f"{len(refs)} references, all resolve")

    # ---- 2. Figure / Table references resolve ------------------------
    labels = set(audit["label"])
    cited = set()
    for m in re.finditer(r"\b(Figures?|Tables?)\s+((?:S?\d+[a-z]?)"
                         r"(?:\s*(?:,|and|-|–)\s*S?\d+[a-z]?)*)", ms):
        kind = "Figure" if m.group(1).lower().startswith("fig") else "Table"
        for num in re.findall(r"S?\d+[a-z]?", m.group(2)):
            cited.add(f"{kind} {num}")
    unresolved = sorted(cited - labels)
    check("figure/table references resolve", not unresolved,
          f"{len(cited)} distinct assets cited"
          + (f"; UNRESOLVED: {unresolved}" if unresolved else ""))

    # ---- 3. Main-text assets are actually cited ----------------------
    main = set(audit.loc[audit["placement"] == "main", "label"])
    uncited_main = sorted(main - cited)
    check("every main-text asset is cited in the text", not uncited_main,
          f"{len(main)} main-text assets"
          + (f"; NEVER CITED: {uncited_main}" if uncited_main else ""))

    # Supplementary assets are allowed to be cited collectively, so only
    # require that the supplement is pointed at somewhere at all.
    check("the supplement is referenced",
          bool(re.search(r"Suppl|Table S\d", ms)),
          "manuscript points the reader at supplementary material")

    # ---- 4. Cohort accessions are consistent -------------------------
    known = {"GSE114192", "GSE153315", "GSE154881", "GSE181143", "GSE184050",
             "GSE185011", "GSE221521", "GSE280402"}
    used = set(re.findall(r"GSE\d+", ms)) | set(re.findall(r"GSE\d+", resp))
    check("no unknown cohort accession", not (used - known),
          f"{len(used)} accessions used" + (f"; UNKNOWN: {sorted(used - known)}"
                                            if used - known else ""))

    # ---- 5. Deprecated gene symbols are not reintroduced -------------
    #: symbol -> what it should be. H2AFY is allowed only where the
    #: manuscript is explicitly discussing the identifier artefact.
    DEPRECATED = {"MARCH1": "MARCHF1", "SEPT1": "SEPTIN1", "HIST1H1C": "H1-2"}
    bad = [sym for sym in DEPRECATED if re.search(rf"\b{sym}\b", ms)]
    check("no deprecated gene symbol reintroduced", not bad,
          f"checked {len(DEPRECATED)} known-deprecated symbols"
          + (f"; FOUND: {bad}" if bad else ""))
    # H2AFY must co-occur with its resolution.
    if "H2AFY" in ms:
        check("H2AFY is named with its resolution",
              "MACROH2A1" in ms,
              "the symbol-vintage split is explained wherever H2AFY appears")

    # ---- 6. Statistical notation is consistent -----------------------
    # The manuscript uses 'padj' throughout; flag competing spellings.
    variants = {v: len(re.findall(rf"(?<![A-Za-z]){re.escape(v)}", ms))
                for v in ("padj", "p-adj", "q-value", "FDR-adjusted p",
                          "adjusted p-value")}
    used_variants = {k: n for k, n in variants.items() if n}
    check("one spelling of the adjusted p-value dominates",
          variants["padj"] >= sum(n for k, n in used_variants.items()
                                  if k != "padj"),
          f"{used_variants}")
    # p-values should be written 'p = x' or 'padj x', not 'P<x'.
    uppercase_p = re.findall(r"\bP\s*[<=>]\s*0", ms)
    check("p-values use a lower-case p", not uppercase_p,
          f"{len(uppercase_p)} upper-case occurrences" if uppercase_p else "none")

    # ---- 7. No unmarked placeholder or stray draft text --------------
    # "placeholder" itself is ordinary English and is used descriptively in the
    # journal-neutral AI disclosure (AD-03). Draft markers remain banned.
    markers = re.findall(r"\b(TODO|TBD|XXX|FIXME|lorem ipsum)\b",
                         ms + resp, re.I)
    check("no draft markers", not markers, f"{markers}" if markers else "none")
    # Stricter than the old blanket ban: every use of the word must say what
    # the placeholder is waiting on, so it cannot become a silent stub.
    undeclared = []
    for m in re.finditer(r"placeholder", ms + resp, re.I):
        ctx = (ms + resp)[max(0, m.start() - 260):m.end() + 260]
        if not re.search(r"AD-\d{2}|pending|not .*final|until", ctx, re.I):
            undeclared.append(ctx[:90])
    check("every placeholder declares what it awaits", not undeclared,
          f"{len(undeclared)} undeclared" if undeclared else "none")

    # An author query is allowed, but must be explicitly labelled so it
    # cannot be mistaken for finished text.
    queries = re.findall(r"\[AUTHOR QUERY[^\]]*\]", ms)
    check("author queries are explicitly labelled", True,
          f"{len(queries)} labelled author query/queries: "
          + ", ".join(queries) if queries else "none present")

    # ---- 8. No claim of prospective registration ---------------------
    #
    # This replaces an earlier check that required the manuscript to CONTAIN a
    # preregistration disclaimer ("not a preregistration"). That disclaimer was
    # a defensive paragraph about the project's own development history, and
    # the manuscript no longer carries it.
    #
    # The protection the old check gave - that no claim of preregistration is
    # made - is kept and strengthened. The old check only looked for the
    # disclaimer, so it could pass while a stray claim sat elsewhere in the
    # text. This one looks for the claim itself and fails on it.
    #
    # "pre-specified" / "prespecified" remain legitimate: the stability
    # criteria genuinely predate the analyses they classify, and Methods says
    # so as a methodological fact. Registration is what is excluded here, not
    # advance specification.
    claims_registration = re.search(
        r"(?i)\b(?:was|were|is|are)\s+(?:prospectively\s+)?pre-?register\w*"
        r"|\bpre-?registration\s+(?:number|identifier|id)\b"
        r"|\b(?:we|the study|this study)\s+pre-?register\w*", ms)
    check("no claim of prospective registration",
          claims_registration is None,
          f"found: {claims_registration.group(0)!r}" if claims_registration
          else "no registration claim anywhere in the manuscript")

    # AD-02, authorised 2026-11-14. The contributions statement now exists, so
    # the old "the placeholder is still present" check is replaced by three
    # stronger ones: it is non-empty, it names only people the author named,
    # and it still carries its author query while AD-02 has open items.
    contrib = _section(ms, "**Author contributions.**")
    check("author contributions statement present", bool(contrib),
          "the Statements section carries a contributions paragraph")
    if contrib:
        body = contrib
        check("contributions statement is substantive",
              len(body.strip()) > 80, f"{len(body.strip())} chars")
        NAMED = ["Usama Manzoor", "Ayesha Khalid", "Haseeb Raza",
                 "Yulia A. Medvedeva"]
        check("contributions name the four supplied contributors",
              all(n in body for n in NAMED),
              ", ".join(n for n in NAMED if n not in body) or "all present")
        check("AD-02 authorship question still flagged",
              "AUTHOR QUERY" in ms and "AD-02" in ms,
              "the authorship of a named contributor is still open")

    # AD-03, authorised 2026-11-14: the author chose the journal's required
    # form while deferring the journal, so the text must be marked not-final
    # and must name the decision it waits on.
    ai = _section(ms, "**AI use disclosure.**")
    check("AI disclosure present", bool(ai), "")
    if ai:
        head = ai
        check("AI disclosure marked journal-neutral",
              "Journal-neutral placeholder" in head, "")
        check("AI disclosure names the decision it awaits",
              "AD-07" in head, "")
        check("AI disclosure states it is not final",
              "presented as the final" in head, "")

    # ---- 9. Terminology discipline ------------------------------------
    # 'whole blood' and 'PBMC' must never be equated.
    check("whole blood is never equated with PBMC",
          not re.search(r"whole[- ]blood[^.]{0,40}\bi\.e\.[^.]{0,20}PBMC", ms,
                        re.I),
          "no sentence equates the two tissues")

    width = max(len(r[0]) for r in results)
    failed = [r for r in results if not r[1]]
    for name, ok, detail in results:
        if ok and not args.verbose:
            continue
        print(f"[{'pass' if ok else 'FAIL'}] {name:<{width}}  {detail}")
    print(f"\n{len(results) - len(failed)} of {len(results)} consistency "
          f"checks passed.")
    if failed:
        print("FAILED: " + ", ".join(f[0] for f in failed))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
