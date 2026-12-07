# Analytical outputs

Two kinds of directory live under `results/revised/`. The distinction matters.

## Scientific outputs — the results

Named by analysis, and these are what the manuscript reports:

| Directory | Contents |
|---|---|
| `annotation/` | biotype assignment, identifier harmonisation |
| `metadata/` | assembled cohort and per-sample metadata |
| `differential_expression/` | per-cohort DE results, per method |
| `meta_analysis/` | cross-cohort synthesis, criterion variants, coverage, calibration |
| `power/` | power and minimum detectable effect |
| `deconvolution/` | xCell enrichment scores and the adjusted model |
| `hobotnica/` | signature quality, nested CV, cross-cohort transfer |
| `stage7/` | leave-one-cohort-out stability; the 1,000-replicate simulation |
| `stage8/` | GO / Reactome enrichment and sensitivity grid |
| `stage9/` | promoter motif scan, background comparison, TF expression evidence |

`stage7/`, `stage8/` and `stage9/` are named historically but hold current
scientific output. `stage10/` holds the manuscript build artefacts and the asset
inventory, which is also current.

## The 17 files the numerical gate re-derives from

Every numerical claim in the manuscript traces to one of these. All are committed
**and tracked**:

```
hobotnica/common_gene_space_composition.csv     hobotnica/cross_cohort_transfer.csv
hobotnica/nested_cv.csv                         hobotnica/nested_cv_skipped.csv
meta_analysis/criterion_variant_summary.csv     meta_analysis/gene_cohort_coverage.csv.gz
meta_analysis/meta_A_protein_coding.csv.gz      meta_analysis/meta_B_lncRNA.csv.gz
meta_analysis/methods_not_meta_analysable.csv   meta_analysis/original_vs_revised.csv.gz
meta_analysis/se_derivation_accounting.csv      stage10/table_01_cohorts.csv
stage7/simulation_performance.csv               stage7/stability_classification.csv.gz
stage8/table_05_go_cc.csv                       stage9/motif_enrichment_results.tsv
stage9/trackA_reproduction.tsv
```

Plus `docs/stage7_design.md`, from which the gate reads the pre-specified stability
thresholds.

```bash
python scripts/manuscript/validate_manuscript_numbers.py
# -> 87 of 87 numerical claims traced to a committed output
```

## Internal records — process, not results

| Directory | What it is |
|---|---|
| `stage11/` – `stage15/` | per-stage revision records, freeze manifests and audits |
| `manuscript_reconstruction/` | journal-selection assessment and the journal-specific manuscript variants |
| `submission_readiness/` | submission-readiness, reproducibility and QA audit |
| `github_reconstruction/` | the audit behind this repository's current documentation |

**These are records of how the work was developed and checked. They are not
findings, and the public scientific narrative does not depend on them.** They are
retained deliberately — several are cited by the verification gates, and they are
the project's audit trail.

If you want the science, read [`../docs/results_summary.md`](../docs/results_summary.md)
and ignore this section.

## Not tracked

Several large intermediates are git-ignored: `meta_analysis/de_long.csv.gz`,
`gene_identity_map.csv.gz`, the `meta_C_combined` and `__no_GSE184050` variants,
`stage7/leave_one_out_full.csv.gz`, and `hobotnica/checkpoints/`. **None is a gate
input.** They are regenerable from the committed inputs, and committing them would
add hundreds of megabytes without adding verifiability.
