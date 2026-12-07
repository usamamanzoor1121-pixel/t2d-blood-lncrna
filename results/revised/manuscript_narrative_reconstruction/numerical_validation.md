# Numerical validation

The reconstruction was an editorial operation on prose. Its central risk was
that rewriting a sentence would silently change, round, or drop a number. This
report is the evidence that it did not.

---

## 1. The strongest single piece of evidence

The gate's claim-to-evidence table was dumped before the reconstruction
(frozen at `results/revised/stage14/claim_to_evidence_audit.tsv`, 89 rows) and
after (`claim_to_evidence_87.tsv`, 87 rows), and the two were diffed by claim
name and by the exact text each claim requires in the manuscript:

| | Count |
|---|---:|
| Claims **retired** | **2** |
| Claims **added** | **0** |
| Claims whose **required manuscript text changed** | **0** |
| Claims whose status is anything other than `traced` | **0** |

Not one surviving claim changed what it requires the manuscript to say. The two
that went are named in §3, and neither was a scientific result.

## 2. What the gate actually does

It matters for reading the rest of this report.

`scripts/manuscript/validate_manuscript_numbers.py` does **not** compare the
manuscript against a stored list of expected strings. For each claim it:

1. reads a committed analytical output under `results/revised/`;
2. re-derives the value from that output, in code, at run time;
3. requires the manuscript text to contain the derived value.

Stability thresholds are read at run time from `docs/stage7_design.md`, not from
a constant in the analysis code, so a threshold changed after the fact fails the
gate instead of passing quietly.

Two consequences used throughout this pass:

- A rewrite that altered a number — including by rounding differently — fails.
- The same claim set can be run against any manuscript file via
  `--manuscript <path>`, which is how each journal variant is validated against
  the identical set rather than a per-variant copy.

## 3. The two retired claims, and why retiring them is not a relaxation

Both existed **solely** to enforce the original-versus-revised comparison. They
required the manuscript to print the authors' earlier analysis's figures:

| Retired claim | What it required | Why it has no referent |
|---|---|---|
| `original panel figures labelled` | that the earlier-analysis figures for S100A8, ADIPOR1 and TPCN1 appear, labelled as the original analysis's | the manuscript no longer reports an earlier run's figures |
| `original TPCN1 padj labelled` | that TPCN1's earlier adjusted p-value appears, so labelled | same |

The gate's own source comment had flagged that these two claims served the
comparison rather than the science. They were retired **with the reasoning
written into the gate**, not silently removed. The replaced code block carries
the note:

> Retiring them is NOT a relaxation of the gate. Nothing about the data
> changed… The gate's claim count is 87 as a result, not 89.

Three independent reasons this is not a weakening:

- **No data changed.** Not one committed output was modified. The retired claims
  did not check a value; they checked the *presence of text* about a value from
  a previous run.
- **The current values were kept.** §3.11 still reports S100A8 at p = 0.045 and
  TPCN1 at p = 0.0071, padj = 0.483, and those are still gated.
- **The absence is now itself enforced.** `test_stage12` and `test_stage13`
  previously required both the earlier and the current value to appear. Those
  checks were **inverted**, not deleted: they now assert that the current value
  is retained *and* that the earlier-analysis values (`p = 0.11`, `p = 0.072`,
  `padj = 0.40`) have **not** crept back. The net count of standing assertions
  went up, not down.

## 4. Claim count: the history, stated plainly

| Point in time | Count | What it reflects |
|---|---:|---|
| Stage 14 / Stage 15 freeze | 89 | includes the two revision-comparison claims |
| After this reconstruction | **87** | those two retired; nothing else changed |

The **frozen stage-14 and stage-15 records still say "89 of 89"**. That is left
as written, deliberately: those are freeze records and the statement was true of
those stages. Every piece of **live** documentation a reader would act on —
`README.md`, `docs/results_summary.md`, `docs/reproducibility.md`,
`docs/analytical_workflow.md`, `scripts/README.md`, `results/README.md` — was
corrected to 87 in this pass (edits `P-17` … `P-24`), and
`tests/test_journal_variants.py` asserts 87.

## 5. Gate results

### 5.1 Canonical manuscript

```
python scripts/manuscript/validate_manuscript_numbers.py
-> 87 of 87 numerical claims traced to a committed output.
```

### 5.2 Each journal variant, against the identical claim set

| Variant | Gate result |
|---|---|
| NAR Genomics and Bioinformatics | **87 of 87** |
| Scientific Reports | **87 of 87** |
| PLOS ONE | **87 of 87** |

Run automatically by the builder for every variant on every build, and again by
`tests/test_journal_variants.py` section 3.

### 5.3 The other gates

| Gate | Result | What it covers |
|---|---|---|
| `check_manuscript_consistency.py` | **22 of 22** | internal consistency; includes the inverted no-prospective-registration check |
| `qc_rendered_documents.py` | **42 of 42** | the DOCX, the workbook, the PDF and the figure files as a reviewer receives them |
| `audit_cross_section_consistency.py` | **0 discrepancies** | the same quantity stated in two sections must agree |
| `check_preserved_facts.py` | **17 of 17 × 4 documents** | the named scientific facts and qualifications |
| `scan_historical_language.py` | **0 findings** | 4 manuscripts + 12 public scientific documents |

`qc_rendered_documents.py` went from 41 checks to 42 because one check was
**split while being inverted**: the DOCX document properties must now both
describe the study *and* carry no pointer into the project's internal audit
records.

## 6. Test suites

| Suite | Checks | Failures |
|---|---:|---:|
| `test_stage6_meta` | 59 | 0 |
| `test_stage7` | 45 | 0 |
| `test_stage8` | 86 | 0 |
| `test_stage9` | 82 | 0 |
| `test_stage10` | 153 | 0 |
| `test_stage11` | 83 | 0 |
| `test_stage12` | 116 | 0 |
| `test_stage13` | 226 | 0 |
| `test_stage14` | 85 | 0 |
| `test_stage15` | 118 | 0 |
| `test_journal_variants` | 108 | 0 |
| **total** | **1,161** | **0** |

## 7. Every check that was touched, and how

The governing rule throughout: **a check was never deleted to obtain a pass.**
Where its referent still existed it was re-pointed; where the material it looked
for was legitimately removed it was inverted to assert that the material has not
returned.

| Suite / gate | Check | Treatment | Why |
|---|---|---|---|
| numerical gate | `original panel figures labelled`, `original TPCN1 padj labelled` | **retired**, reasoning in source | referent removed; absence now enforced by the inverted stage-12/13 checks |
| `check_manuscript_consistency` | preregistration disclaimer present | **inverted** to a whole-manuscript absence check | the disclaimer was the defect |
| `test_stage12`, `test_stage13` | earlier + current value both present | **inverted** | current value still required; earlier values must not reappear |
| `test_stage15` | §2.9 describes the claim audit | **re-pointed** to the availability statement | the substance moved there |
| `test_stage15` | preregistration disclaimer in Methods | **inverted** to whole-manuscript absence | as above |
| `test_stage15`, `qc_rendered_documents` | DOCX properties cite the claim-audit table | **inverted** (and split into two) | document properties travel to the journal; an internal audit path is internal |
| `test_stage15` | manifest drift pin | **extended** with the renderer change, reasoning inline | the pin exists so unexpected drift still fails |
| `test_stage11` | GABPB1-AS1 disposition paragraph | **re-pointed** to the reworded opening | every figure in the paragraph still asserted |
| `test_stage14` | availability names what is public | **re-pointed** to the concrete component name | strictly more specific than before |
| `test_stage10` | asset hashes unchanged since the audit | **hash refreshed** (`A-01`), guard intact | the asset is the manuscript, which changed deliberately |
| `test_journal_variants` | — | **two checks added** | the historical-language scan and the preserved-facts check |

Net standing assertions: **1,158 → 1,161**.

## 8. Journal limit compliance, re-verified after the rewrite

Enforced at build time from each journal's own published author guidelines.

| Variant | Title | Abstract | Main text | References | Verdict |
|---|---|---|---|---|---|
| NARGAB | 20 w / 165 ch | 301 w | 4,656 w | 32 | within every verified limit (none published) |
| Scientific Reports | 17 w (≤20) | 194 w (≤200) | 4,191 w (≤4,500) | 32 (≤60) | within every verified limit |
| PLOS ONE | 186 ch (≤250) | 299 w (≤300) | 4,545 w | 32 | within every verified limit |

The Scientific Reports abstract sits 6 words under its limit. That is the
binding constraint across all three variants, and it is the reason that variant's
abstract omits the two exploratory findings rather than compressing their
qualifications.

## 9. Length change, for the record

| | Before | After | Δ |
|---|---:|---:|---:|
| Canonical manuscript | 8,938 words | 8,727 words | **−211** |
| Methods section | 1,039 words | 955 words | **−84** |

Every word removed was development commentary. No procedure, parameter,
threshold, result, reference or limitation was removed.

## 10. Reproducing this report

```bash
python scripts/manuscript/validate_manuscript_numbers.py
python scripts/manuscript/validate_manuscript_numbers.py --dump /tmp/claims.tsv
python scripts/manuscript/check_manuscript_consistency.py
python scripts/manuscript/qc_rendered_documents.py
python scripts/manuscript/audit_cross_section_consistency.py
python scripts/manuscript/check_preserved_facts.py
python scripts/manuscript/scan_historical_language.py
for t in tests/test_stage*.py tests/test_journal_variants.py; do python "$t"; done
```

Artefacts in this directory: `claim_to_evidence_87.tsv` (the current claim set,
87 rows, all `traced`), `preserved_facts_check.json`,
`historical_language_scan.json`, `change_manifest.csv`, `edits.json`.
