# Decision report: GSE185011 is PBMC-derived, not whole blood

Date: 2026-11-11. Raised during Stage 1 (data validation) of the Medvedeva
scientific revision. This is a decision for the author(s)/user, not one this
session will make unilaterally (Part 8: "do not independently make irreversible
scientific judgments about cohort inclusion").

## The unresolved question

GSE185011's own GEO `tissue` characteristic reads **"Peripheral blood mononuclear
cells"** (confirmed directly from its `series_matrix.txt.gz`, not inferred) — not
whole blood, unlike the other 7 cohorts (`whole blood`/`Whole Blood`/`Blood`/
`peripheral blood`, none of which carry an explicit mononuclear-cell qualifier).
PBMCs exclude neutrophils and other granulocytes entirely by the density-gradient
separation step used to prepare them. The manuscript, README, and
RESULTS_SUMMARY.md all currently describe the dataset uniformly as "8 whole-blood
cohorts" / "466 real samples... pooled across 8 independent public GEO cohorts" —
this was not previously disclosed as a mixed-tissue-type dataset.

This interacts directly with two of Dr. Medvedeva's own review items:
- **Issue 3** (cell-composition confounding): a PBMC sample has, by construction, a
  fundamentally different leukocyte composition than a whole-blood sample (zero
  neutrophil contribution vs. neutrophils typically being the majority whole-blood
  leukocyte population). Pooling PBMC and whole-blood samples into one T2D-vs-
  Control contrast, even analysed per-cohort and never batch-corrected together,
  still means one of the 8 "independent replications" the paper's own replication
  logic depends on is not really testing the same tissue compartment as the other
  7 — a replication-design issue, not merely a covariate-adjustment issue.
- **Issue 15** (accurate conclusions): the manuscript's title and framing
  ("Whole Blood Transcriptomes") would be factually imprecise if left unqualified.

## Available options

1. **Exclude GSE185011 from the primary analysis entirely.** Re-run the 7-cohort
   meta-analysis as primary; report the 8-cohort (PBMC-inclusive) version as a
   disclosed secondary/sensitivity analysis. Cleanest fit with the paper's own
   "whole blood" title and framing; loses 10 samples (5/5) from an already
   small cohort set.
2. **Keep GSE185011, but reframe the paper's scope** to "whole blood and PBMC"
   throughout (title, abstract, methods, Table 1's own Notes column already has
   room for a "PBMC, not whole blood" annotation). Preserves sample size; requires
   touching the title given the master instruction's own default suggested title
   also says "Whole-Blood."
3. **Keep GSE185011 in the primary analysis, but add it as an explicit, clearly-
   labelled limitation**, and additionally report the 7-cohort-whole-blood-only
   result as a named sensitivity check (effectively a hybrid of 1 and 2: primary
   analysis unchanged, two clearly distinguished numbers reported side by side).

## Implications of each option

- Option 1 is the most scientifically conservative and the easiest to defend to a
  careful reviewer (Dr. Medvedeva herself, or any future peer reviewer), at the
  cost of further reduced power in an already power-limited study (Issue 1).
- Option 2 keeps the sample size but requires a title change and a more careful
  Discussion section acknowledging tissue heterogeneity as an additional axis of
  cross-cohort heterogeneity, on top of platform/protocol heterogeneity already
  discussed.
- Option 3 is the most work (two parallel numbers throughout) but gives the
  clearest, most transparent picture and directly anticipates exactly the kind of
  follow-up question a rigorous reviewer would ask either way.

## Recommendation

**Option 3**, leaning toward also fully reporting option 1's 7-cohort number as the
headline "whole-blood-only" result in the abstract, with the 8-cohort PBMC-inclusive
number reported alongside as a named sensitivity analysis. This keeps the paper's
own "whole blood" framing honest without discarding real, already-collected data,
and turns a previously-undisclosed data-quality problem into a disclosed, actively
investigated axis of heterogeneity — consistent with the review's own repeated
emphasis on neutral, complete framing (Issue 11) over either suppressing or
catastrophizing an inconvenient finding.

## What depends on this decision

- Stage 2 (DE methods): whether GSE185011 is included in any "all cohorts" run.
- Stage 4 (deconvolution): GSE185011 would need to be excluded from any whole-
  blood-reference-based deconvolution regardless of the option chosen, since no
  whole-blood deconvolution reference is valid for PBMC input — this part of the
  decision is **not** actually optional; GSE185011 cannot be composition-adjusted
  with a whole-blood reference no matter which option above is chosen for the DE
  analysis itself. It can still be run through a PBMC-appropriate reference
  (e.g. LM22 itself, which is PBMC/leukocyte-derived) separately and labelled
  accordingly, if a composition estimate for it is wanted at all.
- Stage 6/7 (meta-analysis, LOCO, pooled comparison): cohort count changes (7 vs 8)
  ripple through every downstream table's "n cohorts" column.
- Manuscript title/abstract/Methods §2.1/Table 1 (Stage 10).

**This session will proceed with Stage 2+ engineering work treating both the
7-cohort (whole-blood-only) and 8-cohort (PBMC-inclusive) analyses as first-class,
parallel outputs wherever the marginal cost of doing so is low** (i.e., building
the meta-analysis code to take a cohort list as a parameter, not hard-coding 8),
so that whichever option the user ultimately picks is already supported without
rework — but no single number will be presented as "the" primary result in the
manuscript text until the user confirms which option to take.
