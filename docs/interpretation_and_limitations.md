# Interpretation and limitations

## What the results mean

**The negative result is robust.** Under the published criterion no gene reaches
FDR significance — before or after identifier harmonisation, with or without the
PBMC cohort, and in every variant of the criterion tested. The p-value
distribution shows no global inflation (λ = 1.08). And study-specific assembly
identifiers cannot be externally validated, an observation that generalises
beyond this dataset.

**Where the apparent signal comes from.** Harmonising identifiers changes the
candidate list, and two genes that rank highly before harmonisation prove to be
identifier artefacts rather than biology. A regulatory interpretation built on
promoter motifs does not withstand comparison with real promoters. And the
candidate list's apparent stability does not withstand leave-one-cohort-out
analysis.

**Replication criteria are not interchangeable, and the differences are
measurable.** This is the finding with the widest application. Correcting within
coverage stratum raises the family-wise error rate roughly fourfold under a
complete null. Under cohort-specific confounding, every criterion tested except the
directional-concordance gate loses false-discovery control — and that gate's own
point estimate of 0.142 carries a 95% CI of 0.011–0.579, so it does **not**
demonstrate control at a nominal 5% level either. There is no universally optimal
setting in this family, and a study that does not state which trade-off it has
taken has not specified its method.

**Calibration is not false-discovery control.** Genomic inflation,
false-discovery control under confounding, and complete-null family-wise error are
**three distinct properties**. Reporting one does not license a claim about
another.

**Annotation coverage is a first-order effect.** 1.8% of lncRNAs survive the
cross-cohort intersection against 40.7% of protein-coding genes. A pipeline that
applies the same coverage requirement to both biotypes is not applying the same
test to both biotypes.

**Most of the apparent signal may be cell composition.** Adjustment removes 75–98%
of within-cohort signal and leaves eight stable protein-coding genes. This study
cannot distinguish altered transcription within a cell type from an altered
mixture of cell types. It is **measured and disclosed, not resolved.** Resolving it requires measured cell counts, or
sorted-cell or single-cell data.

**What the null licenses.** Not "no effect". At 4.8% power for a 1.20-fold change
the analysis is close to blind to small effects; above about 1.6-fold it is
genuinely constraining. The honest statement is that **no large, consistent,
cross-cohort whole-blood signal exists in these data at these sample sizes.**

**Why the lncRNA evidence is weakest.** Not because lncRNAs were tested and found
null, but because most of them **could not be tested at all**. Cohort coverage
leaves three-quarters of the evaluable lncRNA track outside the reach of the
directional-replication rule, and no lncRNA positive control exists to establish
what signal the pipeline would have detected. The one moderately stable lncRNA has
no functional study in any tissue. **The lncRNA question is closer to unanswered
than to answered negatively.**

**The neutrophil-granule observation remains a hypothesis, not independent
replication.** It agrees with the strongest whole-blood T2D association reported by
a 2,916-participant external study. It is deliberately **not** called replication:
the set shares two genes with the positive control supplying that external
evidence, and removing them leaves one term significant. It is also precisely what
differing neutrophil fractions between cases and controls would produce. It merits
a properly designed test.

**Why motif occurrence proved uninformative.** A short motif matches a 2.2 kb
promoter readily; 7.5–10.4% of an entire motif database does so in every promoter
scanned. With a background of real promoters, nothing in the gene set stands out.
And a motif for a transcription factor not expressed in blood **cannot support a
regulatory claim about blood**.

## What would be required to answer the question

For a whole-blood T2D biomarker: cohorts large enough for the effect sizes actually
in play (≥1.2-fold requires substantially more than 74 vs 50 per cohort at
genome-wide thresholds); measured cell composition; prespecified criteria
benchmarked for false-discovery behaviour under realistic heterogeneity; and
validation in cohorts not used for selection.

For cell-intrinsic or mechanistic lncRNA claims: sorted-cell or single-cell data,
transcript-level quantification in more than one cohort, and direct functional
evidence — ChIP-seq, ATAC-seq or reporter assays — rather than sequence-level motif
matches.

For cross-study reanalysis generally: report the criterion's benchmarked error
behaviour, report per-biotype coverage, and report what the result does under
leave-one-cohort-out.

---

## Limitations

The complete list, as reported in the manuscript. None is omitted here.

1. **Cell composition is not resolved**, only measured. It removes 75–98% of
   within-cohort signal and is the dominant alternative explanation for every
   expression result.
2. **Power is low for small effects** (0.048 at 1.20-fold). Absence of significance
   is not evidence of absence.
3. **lncRNA coverage is severely restricted** (984 of ~18,900 evaluable at k≥3).
4. **No lncRNA positive control exists**, so the lncRNA arm has no demonstrated
   sensitivity.
5. **One biological positive control failed** (TXNIP), bounding what the pipeline is
   shown to detect.
6. **The granule enrichment is not independent** of this study's own positive
   control.
7. **Motif analysis is sequence-level only** and shows no enrichment against real
   promoters.
8. **No formal cross-platform batch correction** in the primary analysis, by
   design; a ComBat-seq comparison is reported separately.
9. **Binary case–control design**: clinical severity metadata (HbA1c, duration,
   treatment) are unavailable for most cohorts.
10. **GSE184050's tissue is ambiguous** ("peripheral blood"); its removal is
    reported for every primary result.
11. **Transcript-level resolution exists in only one cohort**, limiting the
    literature-panel assessment.
12. **Deconvolution used xCell, not CIBERSORTx**, which was unavailable; scores are
    **enrichment scores, not absolute fractions**.
13. **Six of nine promoter sequences were not archived** by the run that first
    produced them and were re-fetched; the serving Ensembl release is unrecoverable.
14. **Per-cohort exclusions were not independently verified** against each source
    study's own quality control.
15. **Nested cross-validation was possible in only three cohorts** (n ≥ 30 per
    group), and the small held-out effect it found is concentrated in the smallest
    of those three — the opposite of the ordering a shared signal would produce —
    in two cohorts that have no sex or age metadata.

## Distinctions this study insists on

Stated once, plainly, because each is easy to lose:

| Not this | But this |
|---|---|
| λ = 1.08 proves FDR control | λ = 1.08 describes the marginal p-value distribution |
| the simulation shows nominal 5% FDR control | no criterion tested demonstrates nominal 5% control; the best point estimate is 0.142 with CI 0.011–0.579 |
| 624 independent validations | 624 **dependent** rows over 42 ordered pairs, summarised at pair level |
| 60 replicated genes | 60 **moderately stable** genes; zero highly stable; moderate stability is not replication |
| measured cell fractions | xCell **enrichment scores** |
| lncRNAs tested and found null | most lncRNAs **could not be tested**; 75.7% fall below the criterion's coverage requirement |
| granule enrichment replicates an external finding | **hypothesis-generating**; not independent of this study's own positive control |
| motifs establish TF regulation | motif occurrence establishes **no** mechanism; no enrichment against real promoters |
| the pipeline detects T2D signal | one biological positive control (TXNIP) **failed** |
| prospectively registered | **not registered**; the stability thresholds were, however, fixed before the analyses that use them |
