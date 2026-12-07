# Scientific source of truth

What the manuscripts are allowed to say, and what each statement is derived
from. This document exists so that the editorial pass could be checked against
something external to itself: every number and every qualification below is
traced to a committed analytical output, not to an earlier draft of the prose.

---

## 1. The authority chain

| Layer | Artefact | Role |
|---|---|---|
| 1 | `results/revised/**` committed outputs | the only source of a reported number |
| 2 | `scripts/manuscript/validate_manuscript_numbers.py` | re-derives each claim from layer 1 and requires the manuscript to contain it |
| 3 | `docs/manuscript_revised.md` | the canonical manuscript — Methods, Results, Limitations, legends, notes, references |
| 4 | `docs/journal_variants/<slug>/overlay.md` | title, abstract, introduction, discussion, conclusions, statements, per journal |
| 5 | `results/revised/manuscript_reconstruction/<slug>/` | the built variant; layer 3 carried verbatim + layer 4 |

Two properties of this chain did the work during the reconstruction.

- **Prose cannot outrun the data.** The gate does not compare the manuscript to
  a stored expected string; it recomputes each value from the committed output
  and then requires the manuscript to contain it. A rewrite that changed a
  number, even by rounding, fails.
- **A variant cannot drift from the canonical.** Methods, Results, Limitations,
  legends, notes and references are carried through verbatim by the builder, so
  no number can differ between variants by construction. The gate is then re-run
  against each built variant independently.

Thresholds are read at run time from `docs/stage7_design.md`, not from a
constant in the analysis code, so a stability threshold changed after the fact
fails the gate rather than passing silently.

## 2. The seventeen facts that must survive any rewrite

These are the qualifications that carry the study's honesty. Each is checked by
`scripts/manuscript/check_preserved_facts.py` in all four manuscripts, as a
disjunction of the phrasings the documents actually use; the prohibitions among
them are checked in both directions, so an affirmative overclaim fails even if a
denial is present elsewhere. Current result: **17 of 17 in all 4 documents**.

| # | Fact | Derived from | Status |
|---|---|---|---|
| 1 | λ = 1.08 describes the marginal p-value distribution and is **not** evidence of false-discovery control | `meta_analysis/criterion_variant_summary.csv` | preserved |
| 2 | No criterion tested demonstrates control at a nominal 5% level | `stage7/simulation_performance.csv` | preserved |
| 3 | Empirical FDR under cohort-specific confounding: fixed-effect 0.579, Stouffer 0.414, concordance gate 0.142 (CI 0.011–0.579) | `stage7/simulation_performance.csv` | preserved; reported to 2 s.f. in the body, full precision in the legend |
| 4 | The 624 cross-cohort transfer rows are **dependent**, over 42 ordered pairs, and are not 624 independent validations | `hobotnica/cross_cohort_transfer.csv` | preserved |
| 5 | **Zero** genes met the *highly stable* criterion | `stage7/stability_classification.csv.gz` | preserved |
| 6 | 60 distinct protein-coding genes and one lncRNA, BAIAP2-DT, met *moderately stable* | same | preserved |
| 7 | Moderate stability is **not** replication | same | preserved |
| 8 | xCell returns **enrichment scores**, not measured cell fractions | `deconvolution/` | preserved |
| 9 | Adjustment removes **75–98%** of within-cohort signal, with its methodological limits stated | `deconvolution/` | preserved |
| 10 | **984** lncRNAs measurable in ≥3 whole-blood cohorts; **94** in all seven | `meta_analysis/gene_cohort_coverage.csv.gz` | preserved |
| 11 | **75.7%** (745 of 984) fall below the gate's six-cohort requirement | `stage7/simulation_performance.csv` | preserved |
| 12 | lncRNAs that **could not be tested** remain distinct from lncRNAs tested and found non-significant | coverage + `meta_B_lncRNA.csv.gz` | preserved |
| 13 | **No** lncRNA positive control, and **no** demonstrated lncRNA sensitivity floor | positive-control tiers | preserved |
| 14 | The neutrophil-granule enrichment is **hypothesis-generating**, not independent replication | `stage8/table_03_go_bp.csv`, `table_05_go_cc.csv` | preserved |
| 15 | The motif analysis establishes **no** transcription-factor or regulatory mechanism | `stage9/motif_enrichment_results.tsv` | preserved |
| 16 | TXNIP remains a **failed** positive control | positive-control tiers | preserved |
| 17 | The NR1H4 motif result is **not** presented as biologically supported (no enrichment against real promoters; 0.00 TPM in blood) | `stage9/`, GTEx v8 | preserved |

## 3. The fifteen limitations

All **15** survive in all four documents, verbatim, in order. Asserted by
`tests/test_journal_variants.py` section 5, which extracts the list from the
canonical manuscript at run time rather than from a hard-coded copy, so a
limitation silently dropped to fit a word limit is a build failure.

Scientific Reports folds Limitations into its Discussion rather than carrying a
separate section, so its overlay holds its own copy of the list; edit `N-54`
keeps that copy word-for-word identical to the canonical list.

Two limitations were **reworded, not weakened**, during this pass:

| # | Limitation | Change |
|---|---|---|
| 13 | Six of nine promoter sequences were not archived and were re-fetched; the serving Ensembl release is unrecoverable | "by the **original** run" → "by the run that **first produced them**". The gap is identical; the phrase no longer stands in for an earlier version of the study. |
| — | (Limitations 1–12, 14, 15) | unchanged |

## 4. What the study may and may not claim

Unchanged by this pass, and restated here so the editorial work can be checked
against it.

**May claim.** That the published criterion returns no significant gene in these
data, with the effect sizes at which that null is informative quantified. That
each analytical choice moves the result by a measured amount. That the
replication criteria differ measurably in error behaviour under known truth.
That a measured fraction of the lncRNA track is testable at all. That a measured
fraction of apparent signal is attributable to cell composition.

**May not claim.** Causation or mechanism. Replication. Biological absence.
Resolution of the cell-composition confound — it is measured, not removed.
Transcript-level conclusions beyond the one cohort with transcript resolution.
Prospective inference, or prespecification beyond the stability thresholds.

## 5. The two senses of "prior work"

The reconstruction turned on keeping these apart. They are different kinds of
statement and need opposite treatment.

| | Prior **published** work | The authors' **own earlier run** |
|---|---|---|
| What | Tkachenko et al. 2025 (ref [1]); Wang et al. 2026 (ref [16]) | an earlier execution of this study's own analysis |
| Status | ordinary science — this study assesses it | development history |
| In the manuscript | retained, named as *published* or *prior* | **removed** |
| Example | "the **published** null is confirmed"; "the promoter-motif interpretation reported in the **prior meta-analysis**" | "the original analysis and the revision are distinguished throughout" |

Confusing the two is how the manuscript acquired its development narrative in
the first place: a legitimate comparison against published work sat beside an
illegitimate comparison against the authors' own earlier output, in the same
sentences, using the same words.

## 6. What a reported value may be compared against

| Comparison | Permitted? | Why |
|---|---|---|
| this analysis vs. a **published** reported value | yes | ordinary assessment of prior literature |
| this analysis under one analytical choice vs. another (method, criterion, cohort set, identifier handling, adjustment) | yes | this is the study's own design and its main contribution |
| this analysis vs. **simulated known truth** | yes | the simulation exists to characterise the criteria |
| this analysis vs. **an earlier run of this analysis** | **no** | a paper reports what its analysis found, not what a previous run of it found |

The last row is the whole of the reconstruction. Removing it cost two numerical
claims, which asserted the presence of earlier-run figures in the text; they
were retired with the reasoning recorded in the gate's source, taking the claim
count from 89 to **87**. No data, threshold, or scientific claim changed.

## 7. Verification

```bash
python scripts/manuscript/validate_manuscript_numbers.py        # 87 of 87
python scripts/manuscript/check_manuscript_consistency.py       # 22 of 22
python scripts/manuscript/qc_rendered_documents.py              # 42 of 42
python scripts/manuscript/audit_cross_section_consistency.py    # 0 discrepancies
python scripts/manuscript/check_preserved_facts.py              # 17 of 17 x 4 docs
python scripts/manuscript/scan_historical_language.py           # 0 findings
```

Machine-readable: `preserved_facts_check.json`, `historical_language_scan.json`.
