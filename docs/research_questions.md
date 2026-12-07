# Research questions

Three questions. The wording follows the manuscript
([`manuscript_revised.md`](manuscript_revised.md), §1) and the analyses that were
actually run.

## Q1 — Does the lncRNA biotype carry signal comparable to protein-coding genes?

*Does extending a replication-focused cross-study analysis to the full lncRNA
biotype reveal signal comparable to that reported for protein-coding genes?*

The prior eight-cohort meta-analysis covered protein-coding genes only. lncRNA
annotation is sparser and less stable, so the question cannot be answered by
running the same pipeline and reading off a count — the analysis must also
establish how much of the biotype is measurable at all.

Addressed by: the annotation and testability analysis, the per-cohort
differential-expression runs, and both cross-cohort synthesis procedures.

## Q2 — Does a proposed small-cohort lncRNA panel hold up in independent public data?

*Does a recently proposed three-lncRNA blood biomarker panel show any cross-cohort
support in independent public data?*

The panel (ENST00000473095, MSTRG.90147.1, ENST00000531992; combined AUC 0.73) was
derived from a discovery/validation design of 8+8 and 85+85 subjects.

Addressed by: the literature-panel assessment, which also had to establish whether
each identifier is externally resolvable at all — one is a study-specific
assembly identifier.

## Q3 — How much of any apparent answer survives changing the analytical choices?

*How much of any apparent answer survives changing the analytical choices, and can
the replication criteria in common use be characterised well enough to say which of
them should be trusted?*

**This is the study's main contribution.** It is answered by varying one factor at
a time:

| Factor varied | How |
|---|---|
| differential-expression method | four methods per cohort where the data permit |
| replication criterion | four variants of the published criterion, plus a fixed-effect alternative, plus 1,000-replicate simulation under known truth |
| cohort inclusion | leave-one-cohort-out across all seven |
| gene identifiers | harmonisation to current HGNC symbols before any cross-cohort comparison, with the pre-harmonisation result retained for comparison |
| blood-cell composition | deconvolution-based adjustment, reported against the unadjusted model |
| validation design | four signature-quality devices, distinguished by whether gene selection is repeated and whether evaluation is held out |

## Status of these questions

**This study is not prospectively registered**, and no part of it should be
described as such. Q1 and Q2 are confirmatory with respect to published
claims; Q3 is an evaluation of analytical sensitivity and its individual
findings are identified as exploratory or confirmatory where they are reported.

**Advance specification where it applies.** The stability-class definitions —
*highly stable*, *moderately stable*, *cohort-dependent* — were fixed before
any leave-one-cohort-out result was computed, and the verification gate reads
those thresholds from the file that defines them at run time rather than from a
constant in the analysis code, so a later change to a threshold shows up as a
gate failure rather than passing silently.
