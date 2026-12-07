# Reproducibility audit — the three manuscript versions

Independent re-derivation of the scientific values, and verification that the
nine named scientific limitations survive in every version. Machine-readable
results in `guard_audit.json` and `submission_readiness_checks.json`.

---

## 1. Numerical re-derivation

The authoritative evidence is 17 committed output files; the derivation script
is `scripts/manuscript/validate_manuscript_numbers.py`, which re-computes each
value from those files and then requires the manuscript text to contain it.
All 17 are present **and tracked in git**, verified file by file.

Run in a **fresh, isolated virtual environment** (not the project venv), with
library versions deliberately *newer* than the pinned ones — pandas 3.1.1
against the pinned 2.3.3, numpy 2.5.5 against 2.2.6, scipy 1.18.1 against
1.15.3:

| Document | Result |
|---|---|
| `docs/manuscript_revised.md` (canonical) | **89 of 89** claims traced |
| NARGAB variant | **89 of 89** |
| Scientific Reports variant | **89 of 89** |
| PLOS ONE variant | **89 of 89** |

**All three versions carry the same scientific values as the canonical
manuscript.** This is structural, not coincidental: the builder carries
Methods, Results, Limitations, figure legends, table notes and references
through verbatim, so no variant owns the text that contains a number.

## 2. Stability-class distinction

Required in each abstract and in the Results/Discussion text. Checked as five
separate properties per document:

| Property | canonical | NARGAB | Sci Reports | PLOS ONE |
|---|---|---|---|---|
| abstract names *highly stable* | PASS | PASS | PASS | PASS |
| abstract names *moderately stable* | PASS | PASS | PASS | PASS |
| abstract states the highly-stable definition (all seven LOO, effect within ±25%) | PASS | PASS | PASS | PASS |
| abstract states the moderately-stable count (60 protein-coding + BAIAP2-DT) | PASS | PASS | PASS | PASS |
| abstract states the ≥5 of 7 threshold | PASS | PASS | PASS | PASS |
| body names both classes | PASS | PASS | PASS | PASS |

## 3. The nine named scientific limitations

Each was checked two ways — the hedge must be **present** and the
corresponding overclaim must be **absent** — because a document can carry the
hedge in one section and contradict it in another.

| ID | Limitation | canonical | NARGAB | Sci Reports | PLOS ONE |
|---|---|---|---|---|---|
| G1 | λ = 1.08 describes the marginal p-value distribution, not FDR control | PASS | PASS | PASS | PASS |
| G2 | the simulation does not establish nominal 5% FDR control | PASS | PASS | PASS | PASS |
| G3 | the 624 transfer observations are dependent, not independent validation | PASS | PASS | PASS | PASS |
| G4 | moderate stability is not replication | PASS | PASS | **FAIL** | PASS |
| G5 | xCell scores are enrichment estimates, not measured fractions | PASS | PASS | PASS | PASS |
| G6 | lncRNA untestability is distinct from tested-but-not-significant | PASS | PASS | PASS | PASS |
| G7 | neutrophil-granule enrichment is hypothesis-generating, not replication | PASS | PASS | PASS | PASS |
| G8 | motif analysis establishes no TF or regulatory mechanism | PASS | PASS | PASS | PASS |
| G9 | TXNIP remains a failed positive control | PASS | PASS | PASS | PASS |

**63 of 64 checks pass. One real defect, in the Scientific Reports version
only — see §4.**

## 4. Discrepancy log

Every discrepancy this audit raised was investigated before being acted on.
Three of the four turned out to be defects in the audit's own checks, and are
recorded as such rather than quietly dropped.

### D-01 — G4 fails in the Scientific Reports version. **REAL DEFECT.**

**What.** Two statements present in the canonical manuscript are absent from
the Scientific Reports version:

- *"Moderate stability is not replication"* — lives **only in the canonical
  Abstract**, which the Scientific Reports version replaced to meet the
  200-word cap.
- *"…the moderately stable subset — 60 protein-coding genes and one lncRNA —
  is not independently replicated"* — lives **only in the canonical
  Conclusions**, and Scientific Reports' suggested structure has no
  Conclusions section, so that section was folded away.

**Why it matters.** Stating stability by pre-specified class rather than
unqualified was Stage 14's CRITICAL 1 correction. A reader of the Scientific
Reports abstract and discussion alone never meets the plain statement that the
60 moderately stable genes are not replicated.

**What is still present**, so the version is not self-contradictory: §2.8
(carried verbatim) states *"One lncRNA (BAIAP2-DT) is moderately stable and one
(GABPB1-AS1) is cohort-dependent; neither is independently replicated"*, the
Discussion states *"the candidate list's implicit stability does not survive
leave-one-cohort-out analysis"*, and the abstract carries the full class
definitions and counts (§2 above). No number is wrong and no claim is
overstated — a hedge has been thinned, not reversed.

**Resolution.** Recorded, with a minimal correction specified in
`proposed_corrections.md`. **Not applied**, because Part 10 of this stage's
brief forbids altering the manuscript baselines during the audit. The proposed
fix adds five words to the Scientific Reports abstract (194 → 199 words,
within the 200-word cap) and restores the canonical phrase exactly.

### D-02 — G6 appeared to fail in all four documents. **AUDIT DEFECT.**

The forbidden pattern `lncRNAs were tested and found null(?! ,| but| -)`
matched the correctly hedged sentence *"Not because lncRNAs were tested and
found null, **but because** most of them could not be tested at all."* The
negative lookahead expected a space before the comma. Pattern corrected to
`(?!.{0,12}\bbut\b)`; all four documents then pass. **No manuscript change
was needed or made.**

### D-03 — eight references appeared uncited in all three PDFs. **AUDIT DEFECT.**

References 3–8, 30 and 31 were reported uncited. The manuscript cites them as
`[3-8,30,31]`; Word's justification inserts a space, so PDF text extraction
yields `[3 -8,30,31]` and the range regex failed. Confirmed present in the
Markdown source and, after de-spacing, in the extracted PDF text. **All 32
references are cited.**

### D-04 — Figures 3 and 5 appeared mismatched to their legends. **AUDIT DEFECT.**

The source-file mapping was correct in every case (`src=True`); the legend
check failed because the expected key phrase was absent from the first 160
characters, and because `False-discovery` extracts as `False -discovery`.
Verified directly: Figure 3's legend opens *"Removing one cohort reorders the
results and changes the candidate list"* (correct for
`Fig_S7f_leave_one_out_stability.png`) and Figure 5's opens *"False-discovery
rate and the sensitivity trade-off under cohort-specific confounding"* (correct
for `Fig_S7b_confounding_tradeoff.png`). **The Stage 15 re-mapping holds.**

### D-05 — main-text word counts differ from the build report. **TOOLING DEFECT, no decision affected.**

`build_journal_manuscripts.py` reported 4,723 (NARGAB) and 4,606 (PLOS ONE)
main-text words; this audit measures 4,997 and 4,880. The difference is the
276-word Limitations section: the builder's section splitter extracts
`### 4.1 Limitations` as its own block, which then fails the builder's
main-text regex and is omitted from the total. The Scientific Reports version
folds Limitations into the Discussion prose, so **the only variant with a
main-text limit was counted correctly** (4,248–4,252 against a 4,500 cap).

Consequence: none for any decision taken. But a journal with both a main-text
limit and a separate Limitations section would have been under-counted.
Recorded in `proposed_corrections.md`.

## 5. Conclusion strengthening

Checked explicitly, in all three versions: none contains "proves", a claim of
a novel biomarker signature, a claim of confirmed independent replication, or
an assertion of biological absence for lncRNAs. Each retains the hedged
central claim (*"do not establish a robust, independently replicated lncRNA
biomarker signature"*) and the testability framing.

**No journal-specific framing strengthens the conclusions beyond the
evidence.** The one deficiency found (D-01) is a thinned hedge, which is the
opposite failure mode, and it is specified for correction.
