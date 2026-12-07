# GitHub reconstruction — summary

**Branch** `scientific-revision-medvedeva` · **base commit** `2e4a446` · **no
remote** · nothing pushed, published or distributed.

---

## What was wrong

The repository's public documentation described the **first-pass analysis**, not
the completed study. Three concrete problems, each verified:

1. **The headline scope was superseded.** The README advertised "466 real samples
   (244 T2D, 222 Control) pooled across 8 independent public GEO cohorts" — a
   pooling the completed study deliberately does not perform. The primary analysis
   is **seven whole-blood cohorts, 456 samples (239 T2D, 217 control)**, with the
   PBMC series held out.
2. **It contradicted the completed findings.** It presented NR1H4 motif hits as "a
   coherent, biologically plausible pattern worth mechanistic follow-up"; the
   completed analysis found **no motif enriched against real promoters** and
   **NR1H4 effectively absent from whole blood** (0.00 TPM, last of 54 GTEx
   tissues). It listed candidate genes later shown non-significant, and one
   (LINC02044) **not evaluable at all**.
3. **`docs/` told the revision's story.** 27 of 32 tracked files there were
   internal stage reports, designs, trackers and audits.

## What was done

**Documentation, not migration.** No file moved, no directory renamed, nothing
deleted — because the numerical gate reads 17 exact paths under `results/` and
reads the pre-specified stability thresholds from `docs/stage7_design.md` **at run
time**. Reorganising would have broken verification for cosmetic gain.

| | |
|---|---|
| Rewritten | `README.md` (original preserved under `preserved_originals/`) |
| New scientific narrative | 11 `docs/` documents + `docs/README.md` index |
| New navigation | `scripts/`, `results/`, `data/`, `tests/` READMEs |
| New metadata | `CITATION.cff` (no DOI asserted), `CONTRIBUTING.md` |
| **Total public documents** | **19** |
| Files moved or deleted | **0** |

The internal 445 files stay in place, labelled as internal in `docs/README.md` and
`results/README.md` so they cannot be mistaken for the scientific story.

## Verification

Every number the task brief supplied was checked against the committed outputs
**before** being used. All verified exactly:

456 / 239 / 217 · λ = 1.08 · FDR 0.5791 / 0.4137 / 0.1420 with CI 0.0109–0.5790 ·
0 highly stable · 60 protein-coding + BAIAP2-DT · 8 adjusted-model genes ·
984 / 94 / 13,220 · 745 of 984 = 75.7% · 75–98% attenuation · 624 rows over 42
ordered pairs.

| Check | Result |
|---|---|
| reconstruction validation | **32 of 32** |
| numerical gate | **89 of 89** claims traced |
| consistency gate | **22 of 22** |
| rendered-document QC | **41 of 41** |
| Python test suites | **1,162 passed, 0 failed** |
| repository ↔ 3 manuscripts | **17 of 17 claims agree**, zero inconsistencies |
| files classified | **1,331**, none unclassified |
| submitted manuscript | unchanged at `7b3960ac…` |

Five discrepancies were investigated rather than assumed. **One needed a real
clarification** — the transfer file holds 1,312 rows, and 624 is the whole-blood
unadjusted cross-cohort subset, so the public docs now state the filter. The other
four were defects in this audit's own checks (a filter on the wrong model label; a
contrast table whose left column deliberately prints each overclaim to deny it;
denials where the negator follows the phrase; and `"90 of 90"`, an Abstract-only
phrasing of a claim that §3.10 carries verbatim into every variant). All are
recorded in `scientific_evidence_map.md`.

## Outstanding decisions

| Item | Owner |
|---|---|
| **Publish the revision code** — 113 of 124 files unpublished; gates NARGAB entirely | authors |
| **Document the R environment** — no `renv.lock`, no R version, **Hobotnica commit unrecorded** | authors |
| **Licence review** — MIT applied but not reviewed against Hobotnica/xCell terms, data licensing or three institutions | authors |
| **`CITATION.cff` author list** — reproduces the authors of record; one contributor's status is open (AD-02) and the file says so | authors |
| **DOI** — none registered, none invented | authors |
| **Whether internal records belong in a public release** — retained and labelled here; exclusion is a choice, not a requirement | authors |

## Recommended next steps

1. **Revoke the GitHub token** supplied in this stage's prompt. It was not used and
   not stored, but it was transmitted in conversation.
2. **Decide on code release.** It is the single highest-value action: it unblocks
   NARGAB, satisfies PLOS ONE's deposition expectation, and strengthens a
   Scientific Reports submission at no cost. Sequenced in
   `../submission_readiness/release_candidate/PRE_RELEASE_CHECKLIST.md`.
3. **Capture the R environment** — `sessionInfo()` or an `renv.lock`, plus
   Hobotnica's commit SHA. Two commands and a note; closes a real blocker.
4. **Review the licence** with the third-party terms in hand.
5. **Read the new README as a stranger would** and say what is still unclear. The
   narrative question — *could an independent researcher understand this project
   without knowing about the revision process?* — is the one judgement here that a
   human should make rather than a checker.

## Status, with the distinctions kept apart

| Condition | State | Basis |
|---|---|---|
| scientifically documented | **YES** | 19 public documents; 35-row evidence map |
| scientifically verified | **YES** | 89/89 from committed outputs, clean environment |
| computationally reproducible | **PARTIAL** | level 4 of 5; levels 2, 3, 5 NOT VERIFIED |
| editorially organised | **YES** | 32/32 validation; all links resolve; no stage narrative in the core documents |
| legally / licensing cleared | **NO** | MIT applied, never reviewed |
| technically ready for public release | **NO** | revision code unpublished; environment undocumented |
| author approved | **NO** | six open author decisions |
| actually published | **NO** | nothing pushed; no remote exists |

**The repository now tells the story of the research.** It is not ready to be
published, and this summary does not claim otherwise.
