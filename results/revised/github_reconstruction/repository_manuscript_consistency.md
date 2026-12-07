# Repository–manuscript consistency

Cross-check of the public documentation against the canonical manuscript and all
three journal-specific versions. Machine-readable in
`repository_manuscript_consistency.json`.

**Result: 17 of 17 tracked claims present in all five documents. Zero
inconsistencies.**

## Numerical agreement

| Claim | public docs | canonical | NARGAB | Sci Reports | PLOS ONE |
|---|---|---|---|---|---|
| seven whole-blood cohorts | yes | yes | yes | yes | yes |
| 456 samples | yes | yes | yes | yes | yes |
| 239 T2D, 217 control | yes | yes | yes | yes | yes |
| 13,220 protein-coding evaluable | yes | yes | yes | yes | yes |
| 984 lncRNA at k≥3 | yes | yes | yes | yes | yes |
| 94 lncRNA in all seven | yes | yes | yes | yes | yes |
| 75.7% below six-cohort coverage | yes | yes | yes | yes | yes |
| λ = 1.08 | yes | yes | yes | yes | yes |
| 0.216 complete-null FWER | yes | yes | yes | yes | yes |
| concordance-gate CI 0.011–0.579 | yes | yes | yes | yes | yes |
| 60 distinct protein-coding, moderately stable | yes | yes | yes | yes | yes |
| BAIAP2-DT | yes | yes | yes | yes | yes |
| 75–98% attenuation | yes | yes | yes | yes | yes |
| 18.1-fold granule enrichment | yes | yes | yes | yes | yes |
| 90 reproduced motif rows | yes | yes | yes | yes | yes |
| TXNIP failed control | yes | yes | yes | yes | yes |
| 624 transfer observations | yes | yes | yes | yes | yes |

## Terminology agreement

The public documentation uses the manuscript's own terms throughout, deliberately,
so that a reader moving between them meets no renaming:

*highly stable* / *moderately stable* / *cohort-dependent*; gene–method row;
coverage stratum; directional-concordance gate; evaluable-gene background;
enrichment score; genomic inflation; matched null; selection-aware null;
testability.

Three terminology decisions worth recording:

- **"gene–method row" vs "gene"** is preserved everywhere. The public docs state
  that 60 distinct genes produce 82 gene–method rows, and `results/README.md` tells
  a reader to use `canonical_id.nunique()`.
- **"enrichment score", never "fraction"**, for xCell outputs — in the README,
  `statistical_methods.md`, `results_summary.md` and the contrast table.
- **"first pass"** is the term used for the superseded analysis, in preference to
  stage language. No core scientific document contains "Stage *n*" (verified).

## Availability-statement agreement

| | Repository | Manuscripts |
|---|---|---|
| Primary data | public GEO, **not redistributed**; accessions tabulated | identical |
| Processed matrices | included under `data/processed/` | not itemised in the manuscripts; no conflict |
| Derived outputs | committed under `results/revised/`; the 17 gate inputs named | manuscripts cite the claim-audit table |
| Code | MIT; **revision code not yet released** — stated plainly in the README and `docs/reproducibility.md` | the three manuscripts' statements assert availability in the present tense, which is **not yet true** |

**One divergence, and it favours the repository.** The three manuscripts' code-
availability statements say the revision code "is released" / "is available"; the
repository says it is **not yet released** and lists the blockers. The repository is
correct as of today.

This is already recorded as a manuscript defect — `C-02` in
`../submission_readiness/proposed_corrections.md` — with each manuscript carrying an
`AUTHOR ACTION REQUIRED BEFORE SUBMISSION` block saying it must not be submitted
before release. **The repository does not repeat the manuscripts' overstatement**,
and no attempt was made to bring the repository into line with it; the
manuscripts are what need correcting.

## Does the repository introduce any new scientific claim?

**No.** Every scientific statement in the public documentation traces to the
manuscript, to a committed output, or to both — mapped claim by claim in
`scientific_evidence_map.md` (35 rows). The repository adds **technical** detail the
manuscripts do not carry — file paths, column names, the exact filter behind the
624 transfer rows, execution order, dependency gaps — which is permitted and does
not contradict anything.

Three places where the repository is **more explicit** than the manuscripts, all
in the conservative direction:

1. the 624-row filter is spelled out, rather than the count being given alone;
2. the five reproducibility levels are graded, with three marked NOT VERIFIED;
3. the code-release gap is stated as current fact.

## Checker artefact recorded

An initial run flagged "90 of 90 motif rows" as present in the public docs and the
canonical manuscript but absent from the three variants. Investigated: that exact
phrasing occurs only in the canonical **Abstract**, which each variant rewrote;
§3.10, carried **verbatim** into all three, states "all 90 published rows, with
identical scores and identical positions", and `trackA_reproduction.tsv` has
exactly **90 rows**. The claim is present everywhere. The checker was matching a
phrasing rather than a claim, and was corrected to match either form. **No
documentation or manuscript change was needed.**
