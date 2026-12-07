# Tests

Several kinds of check live here, and they establish different things.

## The scientific gates

These are the checks that matter to a reader assessing the science. They run
from a clean clone and need only `pandas`, `numpy` and `scipy`.

```bash
python scripts/manuscript/validate_manuscript_numbers.py     # 87 of 87 claims
python scripts/manuscript/check_manuscript_consistency.py    # 22 of 22 checks
python scripts/manuscript/check_repository_integrity.py      # 69 of 69 checks
python scripts/manuscript/check_preserved_facts.py           # 17 facts, 4 docs
python scripts/manuscript/audit_cross_section_consistency.py # 0 discrepancies
python scripts/manuscript/scan_historical_language.py        # 0 findings
python scripts/manuscript/qc_rendered_documents.py           # 42 of 42 checks
```

| Gate | What it establishes |
|---|---|
| `validate_manuscript_numbers.py` | every numeral in the manuscript is re-derived, at run time, from the committed output it came from |
| `check_manuscript_consistency.py` | the manuscript does not contradict itself across sections |
| `check_repository_integrity.py` | the public documentation makes no claim the analysis does not support, states the protected distinctions correctly, and has no broken file reference or invalid command |
| `check_preserved_facts.py` | the seventeen named qualifications survive in all four manuscript documents |
| `audit_cross_section_consistency.py` | a quantity stated in two places agrees with itself |
| `scan_historical_language.py` | no document narrates the project's own editorial history |
| `qc_rendered_documents.py` | the rendered DOCX, workbook and PDF carry no markdown artefacts and no internal audit pointers |

`check_repository_integrity.py --self-test` verifies the integrity checker in
both directions: that it catches the claims it exists to catch, and that it
spares the study's own denials. A checker that passed everything would prove
nothing, and this one was briefly vacuous before the self-test was added.

## Analysis suites

```bash
for t in 6_meta 7 8 9; do python tests/test_stage$t.py; done
python tests/test_journal_variants.py
```

These assert properties of the analysis outputs: that counts in the text match
the committed outputs, that pre-specified thresholds were not altered, that the
scientific hedges are present and the corresponding overclaims absent, and that
the three journal manuscripts carry identical shared content and identical
numbers.

## R suites

```bash
Rscript tests/syntax_check.R
Rscript tests/test_hobotnica_pipeline.R
Rscript tests/test_hobotnica_reference.R
Rscript tests/test_welch_equivalence.R
```

`syntax_check.R` parses every R script. `test_hobotnica_pipeline.R` and
`test_hobotnica_reference.R` check the signature-quality implementation against
reference behaviour, including the calibration point that a chance-level
H-score is ~0.501 and not 0. `test_welch_equivalence.R` checks the Welch's
t-test path against an independent implementation.

The R suites need the R environment described in
[`../docs/R_DEPENDENCIES.md`](../docs/R_DEPENDENCIES.md), including the
Hobotnica package, whose version is **not pinned** — a documented gap that
bounds what the R side can reproduce.

## Internal packaging suites

`test_stage10.py` … `test_stage15.py` audit the project's internal submission
packaging and its development records, not the science. They live with the
internal material they check and are **not part of the public release**,
because several of them read internal correspondence that is deliberately not
published. They remain current and they run in the working repository.

Where one of those suites reads an internal document, the read is guarded on
the document's presence, so a clone without it reports a skip rather than a
failure. The check is not weakened, and its absence is stated rather than
passed over silently.

## What passing does and does not mean

**Does mean:** no numeral in the manuscript contradicts its own committed
output; no pre-specified threshold has been changed silently; the scientific
qualifications the study depends on are present in every manuscript variant;
the public documentation makes no unsupported claim.

**Does not mean** that the analysis pipeline re-executes from raw data, or that
the committed intermediate outputs regenerate. Those are separate claims,
graded honestly in
[`../docs/reproducibility.md`](../docs/reproducibility.md) — levels 2, 3 and 5
are **not verified**.

Test success is not reproducibility. The distinction is kept deliberately
throughout this repository's documentation.
