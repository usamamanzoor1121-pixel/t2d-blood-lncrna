#!/usr/bin/env python3
"""Assert that seventeen named scientific facts and qualifications survive in
every manuscript.

Rewriting prose is the easiest way to lose a qualification. These seventeen are
the ones that carry the study's honesty: what λ does and does not show, that no
criterion demonstrates nominal control, that moderate stability is not
replication, that most lncRNAs could not be tested rather than were tested and
found null, that one positive control failed. Each is checked as a disjunction
of the phrasings the documents actually use, because the canonical manuscript
and the three journal variants legitimately word their abstracts, discussions
and conclusions differently.

Where a fact is a prohibition rather than an assertion -- "moderate stability
must not be described as replication" -- it is checked both ways: the denial
must be present somewhere, and the affirmative overclaim must be absent.

Run::

    python scripts/manuscript/check_preserved_facts.py

Exit code 0 when every fact holds in every document.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/revised/manuscript_reconstruction"

DOCUMENTS = {
    "canonical": ROOT / "docs/manuscript_revised.md",
    "nargab": OUT / "nargab/manuscript_nargab.md",
    "scientific_reports": OUT / "scientific_reports/manuscript_scientific_reports.md",
    "plos_one": OUT / "plos_one/manuscript_plos_one.md",
}

# (id, statement, [any-of patterns], [none-of patterns])
# A document passes a fact when at least one "any-of" pattern matches and no
# "none-of" pattern matches.
FACTS: list[tuple[int, str, list[str], list[str]]] = [
    (1, "lambda = 1.08 describes the marginal p-value distribution and is not "
        "evidence of false-discovery control",
     [r"marginal distribution of p-?values", r"marginal p-?value distribution",
      r"not about\s+false-discovery control"],
     [r"(?i)λ[^.]{0,80}(?:demonstrates|establishes|proves|confirms)[^.]{0,40}"
      r"false-discovery control"]),
    # The manuscript bolds the negation -- "does **not** demonstrate control at
    # a nominal 5% level" -- so the patterns must tolerate inline emphasis.
    (2, "no criterion tested demonstrates control at a nominal 5% level",
     [r"(?i)does\s+\**not\**\s+demonstrate control at a nominal",
      r"(?i)(?:does not|do not|none of these)[^.]{0,90}nominal",
      r"(?i)nominal 5%[^.]{0,60}(?:is not|not demonstrated|not established)"],
     [r"(?i)(?<!not )(?:demonstrates|establishes|confirms) control at a nominal"]),
    (3, "the three false-discovery-rate estimates are reported accurately",
     [r"0\.58 \(95% CI 0\.16"], []),
    (4, "the 624 cross-cohort transfer rows are dependent and are not "
        "independent validations",
     [r"(?i)624[^.]{0,120}(?:dependent|not[^.]{0,30}independent)",
      r"(?i)(?:dependent|not independent)[^.]{0,140}624"],
     [r"(?i)624 independent"]),
    (5, "no gene met the highly stable criterion",
     [r"(?i)no gene[^.]{0,120}highly stable",
      r"(?i)none of them met the stringent highly stable",
      r"(?i)highly stable[^.]{0,60}\b0\b"], []),
    (6, "60 protein-coding genes and one lncRNA (BAIAP2-DT) met the moderately "
        "stable criterion",
     [r"BAIAP2-DT"], []),
    (7, "moderate stability is not described as replication",
     [r"(?i)moderate stability is not replication",
      r"(?i)is not independently replicated",
      r"(?i)do(?:es)? not establish a robust, independently replicated"],
     [r"(?i)(?:60|sixty) replicated genes",
      r"(?i)moderate stability[^.]{0,40}(?:is|constitutes|demonstrates) replication"]),
    (8, "xCell returns enrichment scores, not measured cell fractions",
     [r"(?i)enrichment scores, not[^.]{0,50}fractions",
      r"(?i)not (?:absolute |directly )?(?:measured )?cell fractions"],
     [r"(?i)xCell[^.]{0,60}measured cell fractions\b(?![^.]{0,40}not)"]),
    (9, "cell-composition adjustment removes 75-98% of within-cohort signal, "
        "reported with its methodological limits",
     [r"75[-–]98%"], []),
    (10, "984 lncRNAs measurable in at least three cohorts; 94 in all seven",
     [r"\b984\b"], []),
    (11, "75.7% of evaluable lncRNAs fall below the six-cohort requirement",
     [r"75\.7%"], []),
    (12, "lncRNAs that could not be tested remain distinct from lncRNAs tested "
         "and found non-significant",
     [r"(?i)could not be (?:evaluated|tested)",
      r"(?i)not evaluable at all",
      r"(?i)not a transcript\s+shown to be irrelevant"], []),
    # The forbidden pattern must not fire on the manuscript's own negation,
    # "**No lncRNA positive control was available**", so it requires an
    # affirmative subject rather than merely the words "control was available".
    (13, "no lncRNA positive control and no demonstrated lncRNA sensitivity "
         "floor is claimed",
     [r"(?i)no \**lncRNA positive control",
      r"(?i)no \**positive control was available for the lncRNA"],
     [r"(?i)(?:a|an|one|the) lncRNA positive control (?:was|is) "
      r"(?:recovered|available|established)"]),
    (14, "the neutrophil-granule enrichment is hypothesis-generating, not "
         "independent replication",
     [r"(?i)not independent replication",
      r"(?i)hypothesis-generating"],
     [r"(?i)granule[^.]{0,80}replicates an external"]),
    (15, "the motif analysis establishes no transcription-factor or regulatory "
         "mechanism",
     [r"(?i)establishes no[^.]{0,40}(?:regulatory )?mechanism",
      r"(?i)no motif is enriched",
      r"(?i)shows no enrichment against real promoters",
      r"(?i)cannot support a regulatory claim"],
     [r"(?i)motifs? (?:establish|demonstrate|confirm)[^.]{0,40}regulation"]),
    (16, "TXNIP remains a failed positive control",
     [r"TXNIP"],
     [r"(?i)TXNIP[^.]{0,60}(?:was|is) recovered\b(?![^.]{0,20}not)"]),
    (17, "the NR1H4 motif result is not presented as biologically supported",
     [r"NR1H4"],
     [r"(?i)NR1H4[^.]{0,120}(?:supports|establishes|confirms|demonstrates)"
      r"[^.]{0,60}regulat"]),
]


#: Dash characters are typography, not content. A needle must not depend on
#: whether a clause was set off with an em-dash, an en-dash or a comma, so
#: every dash is folded to a hyphen before matching -- the same reasoning
#: `validate_manuscript_numbers._norm` already applies.
_DASHES = str.maketrans({"—": "-", "–": "-", "−": "-"})


def norm(text: str) -> str:
    """Collapse whitespace and dash typography so a match is about content."""
    return " ".join(text.translate(_DASHES).split())


def main() -> int:
    bodies = {}
    for label, path in DOCUMENTS.items():
        if not path.exists():
            print(f"MISSING {path.relative_to(ROOT)}")
            return 1
        bodies[label] = norm(path.read_text(encoding="utf-8"))

    rows, failures = [], []
    for fid, statement, any_of, none_of in FACTS:
        per_doc = {}
        for label, body in bodies.items():
            present = [p for p in any_of if re.search(p, body)]
            forbidden = [p for p in none_of if re.search(p, body)]
            ok = bool(present) and not forbidden
            per_doc[label] = dict(ok=ok, matched=present[:1], forbidden=forbidden)
            if not ok:
                failures.append(f"F{fid:02d} in {label}")
        rows.append(dict(fact=fid, statement=statement, documents=per_doc))
        mark = "OK  " if all(d["ok"] for d in per_doc.values()) else "FAIL"
        bad = [k for k, d in per_doc.items() if not d["ok"]]
        print(f"{mark} F{fid:02d} {statement[:72]:74s}"
              + ("" if not bad else " -> " + ", ".join(bad)))

    report = ROOT / "results/revised/manuscript_narrative_reconstruction"
    report.mkdir(parents=True, exist_ok=True)
    (report / "preserved_facts_check.json").write_text(
        json.dumps(rows, indent=2, ensure_ascii=False), encoding="utf-8")

    print()
    if failures:
        print(f"{len(failures)} preserved-fact check(s) FAILED: "
              + "; ".join(failures))
        return 1
    print(f"All {len(FACTS)} named scientific facts hold in all "
          f"{len(DOCUMENTS)} manuscripts.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
