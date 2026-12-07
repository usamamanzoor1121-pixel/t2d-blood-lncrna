# Manuscript reconstruction — journal selection and journal-specific manuscripts

One study, three presentations. Produced in the order the brief required: the
suitability assessment first, then manuscripts for the targets it selected.

## What is here

| Path | What it is |
|---|---|
| `journal_selection/journal_metrics.csv` | 15 journals × verified metrics, with per-journal provenance and every gap marked unverified |
| `journal_selection/journal_suitability_matrix.csv` | 15 journals × 14 assessment criteria, each classified 1–5 |
| `journal_selection/final_journal_recommendation.md` | the recommendation: one primary target and two sequential alternatives |
| `nargab/` | NAR Genomics and Bioinformatics submission set |
| `scientific_reports/` | Scientific Reports submission set |
| `plos_one/` | PLOS ONE submission set |

Each submission set holds the manuscript as Markdown and DOCX, 31 figures split
main/supplementary, the supplementary workbook, and a README stating the limits
enforced for that journal.

## Recommendation, in one line each

1. **NAR Genomics and Bioinformatics** (2025 JIF 3.0) — primary. The only
   candidate whose own scope admits "the computational re-analysis of public
   datasets" and states that reproducibility is a strong focus, with real
   precedent for FDR-behaviour benchmarking.
2. **Scientific Reports** (2025 JIF 4.9) — first alternative. Publishes
   technically sound work irrespective of perceived impact, has verified
   precedent for GEO T2D transcriptomic reanalysis, and is the cheapest of the
   three.
3. **PLOS ONE** (no JIF published, by policy) — second alternative. The only
   candidate that states outright that it considers negative and null results.

Two of the 3–5 shortlisted journals were **deliberately not drafted**:
**Genomics, Proteomics & Bioinformatics**, because its article types could not
be verified (its instructions URL returns HTTP 404) and drafting before a scope
enquiry would be wasted work; and **Endocrinology, Diabetes & Metabolism**,
because it is only the right choice if the authors prefer a clinical readership
to a genomics one, which is their call. Both are one build-config entry away if
wanted.

## How the three manuscripts cannot drift apart

The builder carries **Methods, Results, Limitations, figure legends, table notes
and references through verbatim** from `docs/manuscript_revised.md`. Only the
title, abstract, keywords, introduction, discussion, conclusions, statements and
section order come from the per-journal overlay in
`docs/journal_variants/<slug>/overlay.md`. No variant owns the text that
contains a number, so no number can differ.

That is then verified rather than assumed:

- the **same 89 numerical claims** are re-derived against each variant —
  `validate_manuscript_numbers.py --manuscript <variant>` reports **89 of 89**
  for all three;
- **all 15 limitations** are asserted present in every variant;
- the **journal limits verified from each journal's own author guidelines** are
  enforced at build time, so an over-length abstract fails the build;
- `tests/test_journal_variants.py` (106 checks) asserts the shared sections are
  identical to the canonical manuscript, that no removed overclaim reappears,
  and that no conclusion is stronger in any variant.

The gate earned its keep: it caught all three of my adapted abstracts dropping
the pre-specified *highly stable* / *moderately stable* class distinction, which
Stage 14 had added as a critical correction. The precision was restored, and for
Scientific Reports it displaced other abstract material rather than being traded
away.

## Genuinely different between the three

Not reformatting. Each is a real editorial adaptation:

- **Section order.** Scientific Reports places Methods **after** the Discussion,
  so its sections renumber (Results 3→2, Discussion 4→3, Methods 2→4) and every
  internal §-reference is remapped to match. PLOS ONE places Materials and
  Methods **before** Results. NARGAB keeps the canonical order.
- **Limitations placement.** Scientific Reports forbids subheadings in the
  Discussion, so its 15 limitations are folded into the Discussion prose as a
  numbered list; the other two keep them as their own section.
- **Length.** Scientific Reports' abstract is 194 words against a 200-word cap
  and its main text 4,252 against 4,500; PLOS ONE's abstract is 297 against 300.
  NARGAB publishes no limit, so none is enforced and that is stated.
- **Framing.** NARGAB leads with the criterion-benchmarking contribution and
  treats T2D as the testbed. Scientific Reports states plainly that the
  contribution is the sensitivity measurement, not a discovery. PLOS ONE carries
  a dedicated Introduction paragraph giving the rationale for the reanalysis,
  which its replication clause requires.
- **Statements.** NARGAB gets a FAIR/open-source statement; PLOS ONE gets a
  third-party-data availability statement naming accessions and a note that a
  Zenodo deposit would satisfy its DOI requirement; Scientific Reports gets its
  mandatory data availability section.

## Not ready to submit, and why

Each manuscript carries these in its own Statements section rather than in a
covering note:

1. **Public release of the revision code and data is outstanding.** A public
   MIT-licensed repository exists for the *original* pipeline; this revision has
   never been pushed. At NARGAB and effectively at PLOS ONE this is a condition
   of publication. Every variant's availability statements are written as they
   will read *after* release and are marked **must not be submitted before it
   has**.
2. **AD-02 authorship is unresolved** — Haseeb Raza is credited as a
   contributor but is not in the submitted author list, and CRediT use was
   marked "unsure".
3. **The AI-use disclosure awaits the journal's required wording** (AD-03),
   which selecting a journal unblocks.
4. **APC and LMIC waiver eligibility is unverified** (USD 1,790–3,625 list).

Nothing here has been pushed, published, submitted or distributed, and the
repository has no git remote.
