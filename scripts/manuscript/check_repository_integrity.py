#!/usr/bin/env python3
"""Repository-wide scientific integrity checks for the public-facing files.

The numerical gate (``validate_manuscript_numbers.py``) re-derives every claim
in the manuscript from a committed output. It does not look at the README, the
documentation set, the citation file or the test documentation -- and those are
what a visitor to the repository reads first. This script covers them.

Three kinds of check:

1. **Forbidden claims.** Statements that the completed analysis does not
   support: that calibration demonstrates false-discovery control, that any
   criterion achieved nominal 5% FDR, that genes were highly stable, that
   moderate stability is replication, that xCell returns measured cell
   fractions, that the dependent transfer rows are independent validations,
   that the motif scan established a regulatory mechanism, that NR1H4 is
   expressed in blood, or that TXNIP was recovered.

2. **Required distinctions.** Where a document states a figure it must state
   it correctly: seven whole-blood cohorts and 456 samples for the primary
   analysis, 624 transfer rows and not the file's 1,312 total, lncRNA coverage
   separated from lncRNA non-significance.

3. **Mechanical integrity.** Every relative link and inline file path in a
   public document must resolve, and every shell command the documentation
   tells a reader to run must name a file that exists.

Separating a claim from its denial is the hard part, and it matters more here
than in an ordinary linter: the denials *are* the paper. "None of these
demonstrates control at a nominal 5% level" and "no gene met the highly stable
criterion" are findings, and a checker that flagged them would invert the
science it exists to protect. A match is therefore exempted when a negator
governs it -- searched in the match itself plus the 44 characters before it.

Two earlier versions of this were wrong in opposite directions, and both
mistakes are worth recording because each is easy to repeat:

* Scoping negation to the whole **sentence** was too generous. "λ = 1.08 --
  confirms the null result reflects real absence of signal, not broken
  statistics" denies something else entirely, and a sentence-wide rule let
  that claim straight through.
* Using ``[^.]`` as the within-sentence filler was too strict. The prose is
  full of decimals, so a class excluding every period cannot step over "1.08",
  and a pattern anchored before a number could never reach its object. See
  ``_FILL``.

`--verbose` prints the spans exempted as denials, so the exemption stays
auditable rather than invisible.

Run::

    python scripts/manuscript/check_repository_integrity.py
    python scripts/manuscript/check_repository_integrity.py --verbose

Exit code 0 when every check passes.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

ROOT = Path(__file__).resolve().parents[2]

# --------------------------------------------------------------------------
# The public-facing surface: what a visitor to the repository reads.
# Internal provenance (docs/stage*, docs/review/, docs/decision_reports/,
# results/revised/stage1*/, github_reconstruction/, submission_readiness/,
# manuscript_narrative_reconstruction/) is deliberately NOT scanned. Those are
# working records and are expected to discuss the project's own history; they
# are fenced off by docs/README.md's own "not the study" heading and are
# excluded from the public release.
# --------------------------------------------------------------------------
PUBLIC_FILES = [
    "README.md",
    "CONTRIBUTING.md",
    "CITATION.cff",
    "docs/README.md",
    "docs/study_overview.md",
    "docs/study_design.md",
    "docs/research_questions.md",
    "docs/cohorts_and_samples.md",
    "docs/analytical_workflow.md",
    "docs/statistical_methods.md",
    "docs/results_summary.md",
    "docs/interpretation_and_limitations.md",
    "docs/data_availability.md",
    "docs/reproducibility.md",
    "docs/software_environment.md",
    "docs/figure_guide.md",
    "docs/manuscript_revised.md",
    "scripts/README.md",
    "results/README.md",
    "tests/README.md",
    "data/README.md",
]

# --------------------------------------------------------------------------
# Forbidden claims. (id, description, pattern)
# --------------------------------------------------------------------------
FORBIDDEN: list[tuple[str, str, str]] = [
    # -- calibration is not false-discovery control ----------------------
    ("lambda-proves-fdr",
     "lambda / genomic inflation presented as evidence of FDR control",
     r"(?:λ|lambda|genomic inflation)[^.]{0,90}\b(?:confirms?|demonstrates?|"
     r"establishes?|proves?|shows?|indicates?)\b[^.]{0,60}"
     r"(?:false[- ]discovery|FDR)\s*control"),
    ("lambda-proves-absence",
     "lambda presented as evidence that there is genuinely no signal",
     r"(?:λ|lambda)[^.]{0,120}\b(?:confirms?|demonstrates?|proves?|shows?)\b"
     r"[^.]{0,80}(?:real absence of signal|genuine absence|truly no signal|"
     r"absence of signal)"),
    ("nominal-fdr-control",
     "a criterion described as achieving nominal 5% FDR control",
     r"(?<!not )(?<!does not )(?:demonstrat\w+|establish\w+|achiev\w+|"
     r"confirm\w+|maintain\w+)[^.]{0,50}\bnominal\s*(?:5\s*%|five per ?cent)"),
    # -- gene stability --------------------------------------------------
    ("highly-stable-genes",
     "genes claimed to have met the highly stable criterion",
     r"\b(?:\d+|one|two|three|several|many|some)\s+(?:genes?|lncRNAs?)\b"
     r"[^.]{0,40}\bmet the\b[^.]{0,20}\bhighly stable\b"),
    ("moderate-is-replication",
     "moderate stability equated with replication",
     r"moderate(?:ly)? stab\w+[^.]{0,60}\b(?:is|are|constitutes?|"
     r"demonstrates?|represents?|means?)\s+(?:independent\s+)?replicat"
     r"|\b(?:60|sixty)\s+replicated\s+genes"),
    # -- cell composition ------------------------------------------------
    ("xcell-as-fractions",
     "xCell output described as measured cell fractions or proportions",
     r"xCell[^.]{0,80}\b(?:measured|absolute|actual|true)\s+"
     r"(?:cell\s+)?(?:fractions?|proportions?|percentages?|counts?)"
     r"(?![^.]{0,40}\bnot\b)"),
    ("deconvolution-measured",
     "deconvolution described as measuring blood-cell proportions directly",
     r"deconvolution[^.]{0,60}\b(?:measures?|measured|quantifies|"
     r"quantified)\b[^.]{0,40}(?:cell\s+)?(?:proportions?|fractions?)"),
    # -- lncRNA testability ----------------------------------------------
    ("all-lncrna-testable",
     "a claim that the whole lncRNA biotype was testable",
     r"\b(?:all|every|the (?:entire|full|whole))\s+lncRNAs?\b"
     r"[^.]{0,50}\b(?:were|was|are|is)\b[^.]{0,30}\b(?:test\w+|evaluat\w+|"
     r"assess\w+|measur\w+)"),
    ("lncrna-sensitivity-floor",
     "a demonstrated lncRNA sensitivity floor or lncRNA positive control",
     r"\b(?:a|an|one|the|established|validated|demonstrated)\s+"
     r"lncRNA\s+positive\s+control\b[^.]{0,30}\b(?:was|is|were)\s+"
     r"(?:recovered|available|established|identified|used)"
     r"|demonstrated\s+lncRNA\s+sensitivity"),
    ("lncrna-tested-null",
     "lncRNAs described as tested and shown to be irrelevant/absent",
     r"lncRNAs?\b[^.]{0,60}\b(?:shown|demonstrated|proven)\s+to\s+be\s+"
     r"(?:irrelevant|absent|unrelated|uninvolved)"),
    # -- transfer dependence ---------------------------------------------
    ("transfer-independent",
     "the dependent transfer rows presented as independent validations",
     r"\b624\b[^.]{0,60}\bindependent\b"
     r"|\bindependent\s+validations?\b[^.]{0,40}\b624\b"),
    ("transfer-1312-as-analysis",
     "all 1,312 file rows described as the transfer analysis",
     r"\b1,?312\b[^.]{0,70}\b(?:transfer|cross-cohort)\s+"
     r"(?:observations?|analys\w+|validations?|comparisons?)"
     r"(?![^.]{0,60}\btotal\b)"),
    # -- motif / mechanism -----------------------------------------------
    ("motif-mechanism",
     "motif results presented as establishing TF binding or regulation",
     r"motifs?\b[^.]{0,70}\b(?:establish\w*|demonstrat\w+|confirm\w+|"
     r"prove\w*|reveal\w+|identif\w+)\b[^.]{0,50}"
     r"(?:regulatory mechanism|transcription[- ]factor binding|TF binding|"
     r"regulation of)"),
    ("nr1h4-expressed",
     "NR1H4 presented as expressed in blood or as a supported regulator",
     r"NR1H4\b[^.]{0,80}\b(?:is|was)\s+expressed\b"
     r"|NR1H4\b[^.]{0,80}\b(?:regulates?|drives?|controls?)\b"),
    # -- positive controls -----------------------------------------------
    ("txnip-recovered",
     "TXNIP described as a successful positive control",
     r"TXNIP\b[^.]{0,60}\b(?:was|is)\s+(?:successfully\s+)?"
     r"(?:recovered|detected|confirmed|validated)\b(?![^.]{0,20}\bnot\b)"),
    # -- replication / publication status --------------------------------
    ("replication-demonstrated",
     "the study described as having demonstrated replication",
     r"\b(?:we|this (?:study|analysis)|the (?:study|analysis))\b"
     r"[^.]{0,40}\b(?:demonstrat\w+|establish\w+|achiev\w+)\b"
     r"[^.]{0,30}\bindependent replication\b"),
    ("published-status",
     "the manuscript implied to be published or accepted",
     r"\b(?:has been|was|is now)\s+(?:published|accepted)\s+in\b"
     r"|\bpublished in\s+(?:NAR|Scientific Reports|PLOS)"),
    ("preregistration",
     "a claim of prospective registration",
     r"\b(?:was|were|is|are)\s+(?:prospectively\s+)?pre-?register\w*"
     r"|\bpre-?registration\s+(?:number|identifier|id)\b"),
    # -- cohort / sample counts for the PRIMARY analysis -----------------
    ("eight-cohort-primary",
     "eight cohorts or 466 samples described as the primary analysis",
     r"\b(?:8|eight)\s+whole[- ]blood\s+cohorts?"
     r"|\b466\s+samples?\b[^.]{0,60}\bprimary\b"
     r"|\bprimary analysis\b[^.]{0,60}\b(?:8|eight)\s+cohorts?"
     r"|\bprimary analysis\b[^.]{0,40}\b466\b"),
]

# --------------------------------------------------------------------------
# Required facts: if a document raises the topic at all, it must get it right.
# (id, description, trigger pattern, required pattern)
# --------------------------------------------------------------------------
REQUIRED_IF_MENTIONED: list[tuple[str, str, str, str]] = [
    ("transfer-dependence",
     "wherever the 624 transfer rows appear, their dependence is stated",
     r"\b624\b",
     r"\bdependent\b|\bnot[^.]{0,40}independent\b|\bpair level\b"
     r"|\bpair-level\b|\b42 ordered\b"),
    ("lambda-qualified",
     "wherever lambda = 1.08 appears, it is qualified",
     r"λ\s*=\s*1\.08|lambda\s*=\s*1\.08",
     r"marginal|not (?:evidence|about|a statement about)|describes the"),
    ("highly-stable-zero",
     "wherever the stability classes appear, zero highly stable is stated",
     r"highly stable",
     r"\bno gene\b|\bzero\b|\bnone\b|\b0\b|\bnot a single\b"),
    # Triggered only where xCell OUTPUT is interpreted, not where the package
    # is listed as a dependency or a directory is described. A requirements
    # table saying "xCell | third-party, GitHub" needs no caveat; a sentence
    # that reports what the deconvolution found does.
    ("xcell-qualified",
     "wherever xCell output is interpreted, enrichment-score status is stated",
     r"xCell[^.]{0,80}\b(?:score|output|estimate|fraction|proportion|"
     r"abundance|composition|adjust\w*|remove[sd]?|attenuat\w+)",
     r"enrichment scores?|not (?:absolute|measured|direct)"),
]

# --------------------------------------------------------------------------
# Numbers that must be stated correctly wherever they are stated at all.
# (id, description, wrong pattern, note)
# --------------------------------------------------------------------------
WRONG_NUMBERS: list[tuple[str, str, str]] = [
    ("primary-456",
     "the primary analysis is 456 samples, not 466",
     r"\b466\s+samples\b(?:(?!\bsensitivity\b|\bassembled\b|\beight\b|"
     r"\ball eight\b)[^.]){0,90}\b(?:whole[- ]blood|primary|meta-analys\w+|"
     r"analysed|analyzed|cohorts?)\b"),
    ("primary-seven",
     "the primary analysis is seven whole-blood cohorts",
     r"\b(?:8|eight)\s*(?:/\s*8)?\s+(?:public\s+)?(?:whole[- ]blood\s+)?"
     r"cohorts?\b(?:(?!\bassembled\b|\bGEO series\b)[^.]){0,40}"
     r"\b(?:primary|final|analys\w+|processed|meta-analys\w+)\b"
     r"|\b(?:final|primary)\b[^.]{0,30}\b(?:8|eight)\s*(?:/\s*8)?\s+cohorts?\b"
     r"|\ball\s+(?:8|eight)\s+processed\b"),
    ("lncrna-984",
     "984 lncRNAs measurable in >=3 cohorts; 94 in all seven",
     r"\b984\s+lncRNAs?\b[^.]{0,60}\ball\s+(?:7|seven)\b"),
    ("coverage-757",
     "745 of 984 (75.7%) fall below the six-cohort requirement",
     r"\b75\.7\s*%[^.]{0,60}\b(?:above|exceed|meet|met)\b"),
]


def load(rel: str) -> str | None:
    p = ROOT / rel
    if not p.is_file():
        return None
    return p.read_text(encoding="utf-8", errors="replace")


def norm(t: str) -> str:
    """Collapse whitespace so a phrase split over wrapped lines still matches."""
    return " ".join(t.split())


# A sentence carrying any of these is denying the claim, not making it. The
# denials are the study's findings, so they must never be flagged.
NEGATOR = re.compile(
    r"\b(?:no|not|none|never|neither|nor|without|cannot|can't|fails? to|"
    r"failed to|nothing|does not|do not|did not|is not|are not|was not|"
    r"were not|rather than|instead of|only)\b"
    r"|\*\*not\*\*|\bun(?:able|supported|verified)\b", re.IGNORECASE)

# Sentence splitter that does not break on "e.g.", decimals, or section marks.
_SENT = re.compile(r"(?<=[.!?])\s+(?=[A-Z**>|])")


def sentences(text: str) -> list[str]:
    return [s for s in _SENT.split(norm(text)) if s.strip()]


#: How far before a match to look for the negator that governs it. Wide enough
#: to catch "None of these demonstrates…" and "it does not demonstrate…";
#: narrow enough that an unrelated negation elsewhere in the same sentence does
#: not excuse the claim. Scoping negation to the whole sentence was tried first
#: and was wrong: "λ … confirms the null result reflects real absence of signal,
#: not broken statistics" denies something else entirely, and a sentence-wide
#: rule let that claim through.
LOOKBACK = 44

#: Some denials put the negator *after* the phrase: "an exact binomial test
#: treating them as 624 independent observations would be invalid". A short
#: forward window catches those.
LOOKAHEAD = 60
TRAILING_NEGATOR = re.compile(
    r"\b(?:would be invalid|is invalid|are invalid|is not reported|"
    r"not reported|would be wrong|rather than|does not follow|"
    r"is not|are not|not replicati\w*|not independent)\b", re.IGNORECASE)

#: `interpretation_and_limitations.md` carries a two-column contrast table
#: whose entire left column is a list of overclaims printed in order to be
#: refuted in the right column -- "λ = 1.08 proves FDR control | λ = 1.08
#: describes the marginal p-value distribution". The refutation lives in the
#: column header, far outside any negation window, so each row reads as a
#: claim to a text scanner when it is the exact opposite. Tables introduced by
#: such a header are removed before scanning, and the count is reported so the
#: exemption is visible rather than silent.
CONTRAST_HEADER = re.compile(
    r"^\s*\|\s*(?:not this|the claim|overclaim|wrong|incorrect|myth)\s*\|",
    re.IGNORECASE)


def strip_contrast_tables(text: str) -> tuple[str, int]:
    """Remove refutation tables; return the text and how many rows were cut."""
    out, cut, in_tbl = [], 0, False
    for line in text.splitlines():
        if CONTRAST_HEADER.match(line):
            in_tbl, cut = True, cut + 1
            continue
        if in_tbl:
            if line.lstrip().startswith("|"):
                cut += 1
                continue
            in_tbl = False
        out.append(line)
    return "\n".join(out), cut


#: Within-sentence filler. `[^.]` looks right and is wrong here: the prose is
#: full of decimals -- "λ = 1.08", "p = 0.045", "75.7%" -- and a class that
#: excludes every period cannot cross them, so a pattern anchored before a
#: number can never reach its object. Written out, the first version of this
#: checker silently failed to flag "λ=1.08 — confirms the null result reflects
#: real absence of signal" for exactly that reason. This filler stops at a
#: sentence-ending period but steps over a decimal one.
_FILL = r"(?:[^.]|\.(?=\d))"


def _compile(pattern: str) -> re.Pattern[str]:
    return re.compile(pattern.replace("[^.]", _FILL), re.IGNORECASE)


def _scope(text: str, m: re.Match) -> str:
    """The span a negator would have to occupy to be governing this match."""
    return text[max(0, m.start() - LOOKBACK):m.end()]


def _governed(text: str, m: re.Match) -> bool:
    """True if a negator before, inside, or just after the match denies it."""
    if NEGATOR.search(_scope(text, m)):
        return True
    return bool(TRAILING_NEGATOR.search(text[m.end():m.end() + LOOKAHEAD]))


def find_claim(text: str, pattern: str) -> list[str]:
    """Spans that make the claim, excluding those a nearby negator governs.

    Refutation tables are removed first, so the overclaims they quote in order
    to deny them are not mistaken for the claims themselves.
    """
    rx = _compile(pattern)
    n = norm(strip_contrast_tables(text)[0])
    return [n[max(0, m.start() - 90):m.end() + 90]
            for m in rx.finditer(n) if not _governed(n, m)]


def find_denied(text: str, pattern: str) -> list[str]:
    """Spans that matched but were exempted as denials (for --verbose)."""
    rx = _compile(pattern)
    n = norm(strip_contrast_tables(text)[0])
    return [n[max(0, m.start() - 60):m.end() + 40]
            for m in rx.finditer(n) if _governed(n, m)]


# --------------------------------------------------------------------------
# Mechanical integrity: links and commands
# --------------------------------------------------------------------------
MD_LINK = re.compile(r"\[[^\]]*\]\(([^)\s#]+)(?:#[^)]*)?\)")
CODE_PATH = re.compile(r"`([A-Za-z0-9_./-]+\.(?:py|R|sh|nf|md|csv|tsv|txt|yaml|yml|cff|gz|png|xlsx|docx|obo|json))`")
RUN_CMD = re.compile(r"(?m)^\s*(?:\$\s*)?(?:python3?|Rscript|bash|sh)\s+([A-Za-z0-9_./-]+\.(?:py|R|sh))")

# Paths that are legitimately absent: external URLs, gitignored regenerables
# whose absence is documented, and placeholders.
SKIP_PATH = re.compile(
    r"^(?:https?:|mailto:|#)"
    r"|^(?:data/raw/|data/reference/(?:hgnc_complete_set|promoter_|go-basic|goa_human|"
    r"NCBI2Reactome|ReactomePathways|kegg_pathway)|\.hobotnica_src/|work/|venv/)"
    # The internal packaging suites audit development records rather than the
    # science and are not part of the public release. tests/README.md names
    # them precisely so a reader knows what exists and where, which is the
    # opposite of a broken reference.
    r"|^test_stage1[0-5]\.py$"
    r"|<[^>]+>")


_BASENAME_INDEX: dict[str, list[Path]] | None = None


def basename_index() -> dict[str, list[Path]]:
    """Every committed file under the data/result/code trees, by basename.

    The documentation writes source attributions as a directory followed by
    sibling filenames -- "Source: `results/revised/stage8/table_03_go_bp.csv`,
    `table_05_go_cc.csv`" -- so a bare filename is a real, resolvable
    reference, not a broken one. It is accepted only when exactly one file in
    the repository carries that name; an ambiguous or absent basename still
    fails.
    """
    global _BASENAME_INDEX
    if _BASENAME_INDEX is None:
        idx: dict[str, list[Path]] = {}
        for sub in ("results", "data", "docs", "scripts", "tests"):
            d = ROOT / sub
            if not d.is_dir():
                continue
            for p in d.rglob("*"):
                if p.is_file():
                    idx.setdefault(p.name, []).append(p)
        _BASENAME_INDEX = idx
    return _BASENAME_INDEX


def git_ignored(target: str) -> bool:
    """True if the path is deliberately uncommitted.

    Several inputs and large intermediates are gitignored on purpose, with the
    regeneration command recorded in .gitignore itself. The documentation
    names them precisely so a reader knows what to rebuild, so referring to a
    file that is intentionally absent is correct, not broken.
    """
    import subprocess
    cands = [target]
    if "/" not in target:
        cands += [str(p.relative_to(ROOT)).replace("\\", "/")
                  for p in basename_index().get(target, [])]
    for c in cands:
        try:
            r = subprocess.run(["git", "check-ignore", "-q", c],
                               cwd=ROOT, capture_output=True)
            if r.returncode == 0:
                return True
        except Exception:
            return False
    # A documented-regenerable name that exists nowhere and is not tracked:
    # check .gitignore text directly, since check-ignore needs a real path.
    gi = (ROOT / ".gitignore")
    if gi.is_file():
        name = target.rsplit("/", 1)[-1]
        for line in gi.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if line and not line.startswith("#") and line.rsplit("/", 1)[-1] == name:
                return True
    return False


def check_references(rel: str, text: str) -> list[str]:
    """Every relative link and inline path in a public document must resolve."""
    bad = []
    base = (ROOT / rel).parent
    seen = set()
    # A filename used as a link's display text -- [`table_01_cohorts.csv`](path)
    # -- is not an independent reference; the href beside it is the reference.
    # Scan hrefs from the full text, then bare code spans from the text with
    # links removed, so each reference is judged once.
    delinked = MD_LINK.sub("", text)
    for m in list(MD_LINK.finditer(text)) + list(CODE_PATH.finditer(delinked)):
        target = m.group(1)
        if target in seen or SKIP_PATH.search(target):
            continue
        seen.add(target)
        # Markdown links resolve relative to the file; inline code paths are
        # written repo-relative in this project. Accept either.
        if (base / target).exists() or (ROOT / target).exists():
            continue
        # A bare filename resolves if exactly one file in the repo has it.
        if "/" not in target and len(basename_index().get(target, [])) == 1:
            continue
        # Deliberately uncommitted, with its rebuild command in .gitignore.
        if git_ignored(target):
            continue
        bad.append(target)
    return bad


def check_commands(rel: str, text: str) -> list[str]:
    """Every documented command must name a script that exists."""
    bad = []
    for m in RUN_CMD.finditer(text):
        script = m.group(1)
        if SKIP_PATH.search(script):
            continue
        if not (ROOT / script).exists() and not (ROOT / rel).parent.joinpath(script).exists():
            bad.append(script)
    return sorted(set(bad))


# --------------------------------------------------------------------------
# Self-test. A checker that passes everything proves nothing, and this one was
# briefly vacuous: it reported a clean repository while the live
# RESULTS_SUMMARY.md on GitHub called λ = 1.08 proof of "real absence of
# signal". These cases pin both directions -- claims that must be caught, and
# the real denials from this corpus that must not be.
# --------------------------------------------------------------------------
MUST_FLAG: list[tuple[str, str]] = [
    ("lambda-proves-absence",
     "genomic inflation λ=1.08 — confirms the null result reflects real "
     "absence of signal"),
    ("lambda-proves-fdr",
     "λ = 1.08, which demonstrates false-discovery control across the set"),
    ("nominal-fdr-control",
     "the concordance gate demonstrates control at a nominal 5% level"),
    ("highly-stable-genes",
     "three genes met the highly stable criterion"),
    ("moderate-is-replication",
     "moderate stability is independent replication of the discovery list"),
    ("moderate-is-replication", "we report 60 replicated genes"),
    ("xcell-as-fractions",
     "xCell returned measured cell fractions for every cohort"),
    ("deconvolution-measured",
     "deconvolution measured the neutrophil proportions directly"),
    ("all-lncrna-testable",
     "all lncRNAs were evaluated in the cross-cohort synthesis"),
    ("lncrna-sensitivity-floor",
     "an lncRNA positive control was recovered, establishing the floor"),
    ("transfer-independent", "the 624 independent cross-cohort validations"),
    ("motif-mechanism",
     "the motifs establish a regulatory mechanism for the candidate set"),
    ("nr1h4-expressed", "NR1H4 is expressed in whole blood"),
    ("txnip-recovered", "TXNIP was recovered as expected"),
    ("published-status", "this work has been published in Scientific Reports"),
    ("preregistration", "the analysis was preregistered before data access"),
    ("primary-seven", "Results Summary (final, 8/8 cohorts)"),
]

MUST_NOT_FLAG: list[str] = [
    # Real sentences from this corpus. Every one is a denial.
    "None of these demonstrates control at a nominal 5% level.",
    "No criterion tested demonstrates false-discovery control at a nominal "
    "5% level.",
    "it does **not** demonstrate control at a nominal 5% level either",
    "no gene in any track met the pre-specified *highly stable* criterion",
    "Moderate stability is not replication: removing the single most "
    "influential cohort multiplies discoveries tenfold.",
    "xCell returns enrichment scores, not measured cell fractions.",
    "An exact binomial test treating them as 624 independent observations "
    "would be invalid; it is not reported.",
    "**No lncRNA positive control was available**, because no consensus "
    "whole-blood lncRNA T2D signature exists to recover.",
    "it is not independent of our positive-control evidence and establishes "
    "no regulatory mechanism",
    "a motif for a transcription factor that is not expressed in blood "
    "cannot support a regulatory claim about blood",
    "TXNIP, the strongest expected biological control, was not recovered.",
    "The manuscript reporting this analysis is **not yet published**.",
    "**This study is not prospectively registered**, and nothing in it "
    "should be described as such.",
]


def self_test(verbose: bool) -> int:
    by_id = {cid: pat for cid, _, pat in FORBIDDEN}
    by_id.update({cid: pat for cid, _, pat in WRONG_NUMBERS})
    bad = 0

    print("\nA. Claims the checker must catch")
    for cid, text in MUST_FLAG:
        pat = by_id.get(cid)
        if pat is None:
            print(f"  [FAIL] unknown check id in self-test: {cid}")
            bad += 1
            continue
        if find_claim(text, pat):
            if verbose:
                print(f"  [PASS] {cid}: {text[:60]}")
        else:
            print(f"  [FAIL] {cid} did NOT catch: {text}")
            bad += 1

    print("\nB. Denials the checker must not catch")
    for text in MUST_NOT_FLAG:
        tripped = [cid for cid, pat in by_id.items() if find_claim(text, pat)]
        if tripped:
            print(f"  [FAIL] flagged a denial as a claim "
                  f"({', '.join(tripped)}): {text}")
            bad += 1
        elif verbose:
            print(f"  [PASS] {text[:60]}")

    print("\n" + "=" * 74)
    total = len(MUST_FLAG) + len(MUST_NOT_FLAG)
    if bad:
        print(f"self-test FAILED: {bad} of {total} cases wrong")
        return 1
    print(f"self-test passed: {len(MUST_FLAG)} claims caught, "
          f"{len(MUST_NOT_FLAG)} denials correctly ignored")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verbose", action="store_true",
                    help="print every file scanned and every pattern tried")
    ap.add_argument("--self-test", action="store_true",
                    help="verify the checker catches claims and spares denials")
    args = ap.parse_args()

    if args.self_test:
        return self_test(args.verbose)

    failures: list[str] = []
    checked = 0

    def fail(msg: str) -> None:
        failures.append(msg)
        print(f"  [FAIL] {msg}")

    def ok(msg: str) -> None:
        if args.verbose:
            print(f"  [PASS] {msg}")

    bodies: dict[str, str] = {}
    missing: list[str] = []
    for rel in PUBLIC_FILES:
        t = load(rel)
        if t is None:
            missing.append(rel)
        else:
            bodies[rel] = t

    print(f"\n1. Public-facing files present ({len(bodies)} of {len(PUBLIC_FILES)})")
    for rel in missing:
        fail(f"public document missing: {rel}")
    for rel in bodies:
        ok(f"present: {rel}")

    print("\n2. Forbidden scientific claims")
    for cid, desc, pat in FORBIDDEN:
        hits, exempt = [], []
        for rel, t in bodies.items():
            hits += [(rel, s) for s in find_claim(t, pat)]
            exempt += [(rel, s) for s in find_denied(t, pat)]
        checked += 1
        if hits:
            fail(f"{cid}: {desc}")
            for rel, ex in hits[:4]:
                print(f"           {rel}: {ex}")
        else:
            ok(f"{cid}: {desc} "
               f"({len(exempt)} sentence(s) exempted as denials)")
            if args.verbose:
                for rel, ex in exempt[:3]:
                    print(f"           denial, not a claim - {rel}: {ex}")

    print("\n3. Required distinctions where the topic is raised")
    for cid, desc, trigger, required in REQUIRED_IF_MENTIONED:
        bad = []
        for rel, t in bodies.items():
            n = norm(t)
            if _compile(trigger).search(n) and not _compile(required).search(n):
                bad.append(rel)
        checked += 1
        if bad:
            fail(f"{cid}: {desc} -> missing in {', '.join(bad)}")
        else:
            ok(f"{cid}: {desc}")

    print("\n4. Numbers stated correctly")
    for cid, desc, wrong in WRONG_NUMBERS:
        hits = []
        for rel, t in bodies.items():
            hits += [(rel, s) for s in find_claim(t, wrong)]
        checked += 1
        if hits:
            fail(f"{cid}: {desc}")
            for rel, ex in hits[:3]:
                print(f"           {rel}: {ex}")
        else:
            ok(f"{cid}: {desc}")

    print("\n5. File references resolve")
    for rel, t in bodies.items():
        bad = check_references(rel, t)
        checked += 1
        if bad:
            fail(f"{rel}: {len(bad)} unresolved reference(s): {', '.join(bad[:6])}")
        else:
            ok(f"{rel}: all references resolve")

    print("\n6. Documented commands name scripts that exist")
    for rel, t in bodies.items():
        bad = check_commands(rel, t)
        checked += 1
        if bad:
            fail(f"{rel}: command target(s) missing: {', '.join(bad)}")
        else:
            ok(f"{rel}: all documented commands resolve")

    print("\n" + "=" * 74)
    if failures:
        print(f"{len(failures)} repository-integrity check(s) FAILED "
              f"out of {checked} performed:")
        for f in failures:
            print(f"  - {f}")
        return 1
    print(f"All {checked} repository-integrity checks passed "
          f"across {len(bodies)} public documents.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
