# Figure and table guide

Every figure and table in the manuscript, what it shows, which file holds
it, and which analysis produced it.

**Why this guide exists.** The figure files are named after the analysis
that produced them (`Fig_S7f_leave_one_out_stability.png`), while the
manuscript numbers them by where they appear (Figure 3). The two schemes
do not line up. Renaming the files would break their recorded provenance
hashes and every reference to them, so the mapping is published here
instead. This file is generated from
`results/revised/stage10/stage10_figure_table_audit.tsv` by
`scripts/manuscript/build_figure_guide.py` — do not edit it by hand.

**Contents:** 7 main figures, 24 supplementary
figures, 7 main tables, 10 supplementary tables
— 48 assets in total. Every one is present and matches the md5
recorded when it was registered.

Two figure sets exist in this repository and should not be confused:

- The figures below, under `results/revised/`, are **the manuscript's**
  figures.
- `data/figures/Fig1_cohort_overview.png` … `Fig4_qqplot.png` are the four
  figures emitted by the `main.nf` cohort-assembly pipeline
  (`05_generate_figures.py`). They are pipeline diagnostics, they are
  **not** manuscript figures, and no manuscript figure number refers to
  them.

---

## Main figures

These seven carry the argument. Read them in order: coverage, the null, stability, the simulation's sensitivity, the simulation's error behaviour, enrichment, and the motif background inversion.

| Label | What it shows | § | File | Produced by |
|---|---|---|---|---|
| **Figure 1** | Gene and lncRNA coverage across whole-blood cohorts, by biotype | 3.1, 3.5 | [`Fig_S6a_coverage_by_biotype.png`](../results/revised/meta_analysis/figures/Fig_S6a_coverage_by_biotype.png) | cross-cohort synthesis (`scripts/meta_analysis/`) |
| **Figure 2** | Published criterion: no significant gene in any of four variants | 3.2 | [`Fig_S6e_criterion_variants.png`](../results/revised/meta_analysis/figures/Fig_S6e_criterion_variants.png) | cross-cohort synthesis (`scripts/meta_analysis/`) |
| **Figure 3** | Leave-one-cohort-out stability of the discovery list | 3.3 | [`Fig_S7f_leave_one_out_stability.png`](../results/revised/stage7/figures/Fig_S7f_leave_one_out_stability.png) | leave-one-cohort-out stability and criterion simulation (`scripts/stage7/`) |
| **Figure 4** | Simulated sensitivity by true effect size, and false positives under the complete null | 3.8 | [`Fig_S7a_sensitivity_and_null.png`](../results/revised/stage7/figures/Fig_S7a_sensitivity_and_null.png) | leave-one-cohort-out stability and criterion simulation (`scripts/stage7/`) |
| **Figure 5** | False-discovery rate and the sensitivity trade-off under cohort-specific confounding | 3.8 | [`Fig_S7b_confounding_tradeoff.png`](../results/revised/stage7/figures/Fig_S7b_confounding_tradeoff.png) | leave-one-cohort-out stability and criterion simulation (`scripts/stage7/`) |
| **Figure 6** | Enrichment of the stability-filtered set against the eligible-gene background | 3.9 | [`Fig_S8a_primary_enrichment_dotplot.png`](../results/revised/stage8/figures/Fig_S8a_primary_enrichment_dotplot.png) | functional enrichment (`scripts/enrichment/`) |
| **Figure 7** | Motif significance inverts by background: shuffled DNA versus real promoters | 3.10 | [`Fig_S9f_significance_by_background.png`](../results/revised/stage9/figures/Fig_S9f_significance_by_background.png) | promoter motif analysis (`scripts/motif/`) |

## Supplementary figures

| Label | What it shows | § | File | Produced by |
|---|---|---|---|---|
| **Figure S1** | P-value distributions per cohort and method | 3.2 | [`Fig_S6b_pvalue_distributions.png`](../results/revised/meta_analysis/figures/Fig_S6b_pvalue_distributions.png) | cross-cohort synthesis (`scripts/meta_analysis/`) |
| **Figure S2** | Forest plots for the highest-ranked genes | 3.3 | [`Fig_S6c_forest_plots.png`](../results/revised/meta_analysis/figures/Fig_S6c_forest_plots.png) | cross-cohort synthesis (`scripts/meta_analysis/`) |
| **Figure S3** | Directional concordance against the exact binomial expectation | 3.8 | [`Fig_S6d_directional_concordance.png`](../results/revised/meta_analysis/figures/Fig_S6d_directional_concordance.png) | cross-cohort synthesis (`scripts/meta_analysis/`) |
| **Figure S4** | Pooled ComBat-seq analysis versus the primary synthesis | 2.4 | [`Fig_S6f_pooled_vs_meta.png`](../results/revised/meta_analysis/figures/Fig_S6f_pooled_vs_meta.png) | cross-cohort synthesis (`scripts/meta_analysis/`) |
| **Figure S5** | Previously proposed candidate list before and after identifier harmonisation | 3.5 | [`Fig_S6g_candidate_comparison.png`](../results/revised/meta_analysis/figures/Fig_S6g_candidate_comparison.png) | cross-cohort synthesis (`scripts/meta_analysis/`) |
| **Figure S6** | Coverage and biotype composition of the evaluable gene set | 3.5 | [`Fig_S7c_coverage_and_biotype.png`](../results/revised/stage7/figures/Fig_S7c_coverage_and_biotype.png) | leave-one-cohort-out stability and criterion simulation (`scripts/stage7/`) |
| **Figure S7** | Technical positive control: sex-differential genes | 3.7 | [`Fig_S7d_positive_control_sex.png`](../results/revised/stage7/figures/Fig_S7d_positive_control_sex.png) | leave-one-cohort-out stability and criterion simulation (`scripts/stage7/`) |
| **Figure S8** | Biological positive control: neutrophil granule gene set | 3.7 | [`Fig_S7e_positive_control_neutrophil.png`](../results/revised/stage7/figures/Fig_S7e_positive_control_neutrophil.png) | leave-one-cohort-out stability and criterion simulation (`scripts/stage7/`) |
| **Figure S9** | Stability of the previously proposed candidates | 3.5 | [`Fig_S7g_candidate_stability.png`](../results/revised/stage7/figures/Fig_S7g_candidate_stability.png) | leave-one-cohort-out stability and criterion simulation (`scripts/stage7/`) |
| **Figure S10** | Signature structure against matched and selection-aware nulls | 3.6 | [`Fig_S5a_global_structure_vs_baseline.png`](../results/revised/hobotnica/figures/Fig_S5a_global_structure_vs_baseline.png) | signature-quality benchmarking (`scripts/hobotnica/`) |
| **Figure S11** | In-sample H-scores against matched random gene-set nulls | 3.6 | [`Fig_S5b_in_sample_hscores.png`](../results/revised/hobotnica/figures/Fig_S5b_in_sample_hscores.png) | signature-quality benchmarking (`scripts/hobotnica/`) |
| **Figure S12** | Cross-cohort signature transfer | 3.6 | [`Fig_S5c_cross_cohort_transfer.png`](../results/revised/hobotnica/figures/Fig_S5c_cross_cohort_transfer.png) | signature-quality benchmarking (`scripts/hobotnica/`) |
| **Figure S13** | Nested cross-validation on held-out samples | 3.6 | [`Fig_S5d_nested_cv_heldout.png`](../results/revised/hobotnica/figures/Fig_S5d_nested_cv_heldout.png) | signature-quality benchmarking (`scripts/hobotnica/`) |
| **Figure S14** | Biotype composition of the assessed signatures | 3.6 | [`Fig_S5e_signature_biotype_composition.png`](../results/revised/hobotnica/figures/Fig_S5e_signature_biotype_composition.png) | signature-quality benchmarking (`scripts/hobotnica/`) |
| **Figure S15** | Enrichment p-value calibration | 3.9 | [`Fig_S8b_pvalue_calibration.png`](../results/revised/stage8/figures/Fig_S8b_pvalue_calibration.png) | functional enrichment (`scripts/enrichment/`) |
| **Figure S16** | Background choice and apparent enrichment | 3.9 | [`Fig_S8c_background_sensitivity.png`](../results/revised/stage8/figures/Fig_S8c_background_sensitivity.png) | functional enrichment (`scripts/enrichment/`) |
| **Figure S17** | Granule gene concept membership | 3.9 | [`Fig_S8d_granule_gene_concept.png`](../results/revised/stage8/figures/Fig_S8d_granule_gene_concept.png) | functional enrichment (`scripts/enrichment/`) |
| **Figure S18** | Enriched-term redundancy clustering | 3.9 | [`Fig_S8e_term_redundancy.png`](../results/revised/stage8/figures/Fig_S8e_term_redundancy.png) | functional enrichment (`scripts/enrichment/`) |
| **Figure S19** | Descriptive annotation of the lncRNA candidates | 3.5 | [`Fig_S8f_lncrna_candidate_annotation.png`](../results/revised/stage8/figures/Fig_S8f_lncrna_candidate_annotation.png) | functional enrichment (`scripts/enrichment/`) |
| **Figure S20** | Motif-match saturation across promoters | 3.10 | [`Fig_S9a_motif_saturation.png`](../results/revised/stage9/figures/Fig_S9a_motif_saturation.png) | promoter motif analysis (`scripts/motif/`) |
| **Figure S21** | Observed versus background motif hit fractions | 3.10 | [`Fig_S9b_observed_vs_background.png`](../results/revised/stage9/figures/Fig_S9b_observed_vs_background.png) | promoter motif analysis (`scripts/motif/`) |
| **Figure S22** | PWM threshold sensitivity | 3.10 | [`Fig_S9c_threshold_sensitivity.png`](../results/revised/stage9/figures/Fig_S9c_threshold_sensitivity.png) | promoter motif analysis (`scripts/motif/`) |
| **Figure S23** | Whole-blood expression of the implicated transcription factors | 3.10 | [`Fig_S9d_tf_blood_expression.png`](../results/revised/stage9/figures/Fig_S9d_tf_blood_expression.png) | promoter motif analysis (`scripts/motif/`) |
| **Figure S24** | PWM similarity clustering of the implicated motifs | 3.10 | [`Fig_S9e_motif_redundancy.png`](../results/revised/stage9/figures/Fig_S9e_motif_redundancy.png) | promoter motif analysis (`scripts/motif/`) |

## Main tables

| Label | What it holds | § | File |
|---|---|---|---|
| **Table 1** | Cohorts, tissue, group sizes, method eligibility and role | 2.1, 3.1 | [`table_01_cohorts.csv`](../results/revised/stage10/table_01_cohorts.csv) |
| **Table 2** | Published criterion: four variants, genes significant in each | 3.2 | [`criterion_variant_summary.csv`](../results/revised/meta_analysis/criterion_variant_summary.csv) |
| **Table 3** | Stability classification of the fixed-effect discovery list | 3.3 | [`stability_classification.csv.gz`](../results/revised/stage7/stability_classification.csv.gz) |
| **Table 6** | Significantly enriched terms against the eligible-gene background | 3.9 | [`table_03_go_bp.csv`](../results/revised/stage8/table_03_go_bp.csv) |
| **Table 7** | Motif enrichment against shuffled DNA and against real promoters | 3.10 | [`motif_enrichment_results.tsv`](../results/revised/stage9/motif_enrichment_results.tsv) |
| **Table 4** | Disposition of every candidate reported in the original analysis | 3.5 | [`table_10_candidate_disposition.csv`](../results/revised/stage8/table_10_candidate_disposition.csv) |
| **Table 5** | The four signature-validation devices compared: data used, whether gene selection is repeated, whether evaluation is held out, main result and main limitation | 3.6 | [`manuscript_revised.md`](../docs/manuscript_revised.md) |

## Supplementary tables

| Label | What it holds | § | File |
|---|---|---|---|
| **Table S1** | Per-cohort covariate availability and adjustability | 2.1 | [`covariate_availability.csv`](../results/revised/metadata/covariate_availability.csv) |
| **Table S1b** | Per-sample covariates as extracted from GEO | 2.1 | [`per_sample_covariates.csv`](../results/revised/metadata/per_sample_covariates.csv) |
| **Table S2** | Gene coverage by biotype and cohort count | 3.5 | [`gene_cohort_coverage.csv.gz`](../results/revised/meta_analysis/gene_cohort_coverage.csv.gz) |
| **Table S3** | Background universe definitions used for enrichment | 2.8 | [`table_02_background_universe.csv`](../results/revised/stage8/table_02_background_universe.csv) |
| **Table S4** | Enrichment sensitivity across gene sets and backgrounds | 3.9 | [`table_08_sensitivity_comparison.csv`](../results/revised/stage8/table_08_sensitivity_comparison.csv) |
| **Table S5** | Exact reproduction of the original motif scan | 3.10 | [`trackA_reproduction.tsv`](../results/revised/stage9/trackA_reproduction.tsv) |
| **Table S6** | Transcription-factor expression and literature verdicts | 3.10 | [`tf_evidence_verdict.tsv`](../results/revised/stage9/tf_evidence_verdict.tsv) |
| **Table S7** | Positive-control gene sets and recovery | 3.7 | [`positive_control_selection.csv`](../results/revised/stage7/positive_control_selection.csv) |
| **Table S8** | External evidence with retrieval provenance and access dates | 3.9 | [`external_evidence_rollup.csv`](../results/revised/stage8/external_evidence_rollup.csv) |
| **Table S9** | Pooled ComBat-seq analysis versus the primary synthesis | 2.4 | [`pooled_vs_meta_matched.csv`](../results/revised/meta_analysis/pooled_vs_meta_matched.csv) |

## Reading the figures against the claims

Three figures are the ones most often misread, so the qualification is
repeated here next to the picture:

- **Figure 2** shows no gene reaching significance under the published
  criterion, and the p-value distribution behind it has λ = 1.08. λ
  describes the marginal distribution of p-values. It is **not** evidence
  of false-discovery control, and it is not evidence that no signal
  exists — power is 0.048 at a 1.20-fold change.
- **Figure 5** shows the false-discovery rate of each criterion under
  cohort-specific confounding. The directional-concordance gate is the
  best of the three at 0.142, with a 95% interval of 0.011–0.579.
  **No criterion tested demonstrates control at a nominal 5% level.**
- **Figure 7** shows motif significance inverting between backgrounds:
  44 motifs significant against shuffled DNA, none against 200 real
  promoters. The analysis establishes **no** transcription-factor binding
  and **no** regulatory mechanism.

Full interpretation and the complete limitations:
[`interpretation_and_limitations.md`](interpretation_and_limitations.md).

