# Cohorts and samples

Generated from the authoritative cohort table,
`results/revised/stage10/table_01_cohorts.csv`, which is itself derived from
the per-sample covariate files and is read by the verification gate. If this
page and that file ever disagree, **the CSV is correct**.

## Primary analysis — seven whole-blood cohorts

**456 samples: 239 T2D, 217 control.**

| GEO accession | Tissue as reported | T2D | Control | Total | DE methods | Notes |
|---|---|---:|---:|---:|---:|---|
| [GSE181143](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE181143) | whole blood | 55 | 75 | 130 | 4 |  |
| [GSE221521](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221521) | Blood | 74 | 50 | 124 | 4 |  |
| [GSE114192](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114192) | whole blood | 52 | 36 | 88 | 4 |  |
| [GSE184050](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184050) | peripheral blood | 25 | 33 | 58 | 2 | GEO tissue field reads 'peripheral blood'; whole-blood status not established |
| [GSE153315](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153315) | Whole Blood | 20 | 10 | 30 | 4 |  |
| [GSE280402](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280402) | whole blood | 8 | 8 | 16 | 4 | sample titles not joinable to count-matrix columns; no covariates attachable |
| [GSE154881](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154881) | Blood | 5 | 5 | 10 | 4 |  |

## Held out — not pooled

| GEO accession | Tissue as reported | T2D | Control | Total | DE methods | Role |
|---|---|---:|---:|---:|---:|---|
| [GSE185011](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE185011) | Peripheral blood mononuclear cells | 5 | 5 | 10 | 2 | PBMC - sensitivity only, never pooled |

All eight series together comprise 466 samples (244 T2D, 222 control). **The primary analysis is
the seven whole-blood cohorts only (456 samples).** GSE185011 is
peripheral blood mononuclear cells, a different tissue, and pooling it with
whole blood would conflate two cell populations; it is reported separately
wherever it is reported at all.
## Inclusion and exclusion

Series were included if they provided whole-blood (or, for the held-out series,
PBMC) expression data from T2D cases and controls in a form joinable to sample
metadata. Within series, samples were excluded for:

- tuberculosis comorbidity, which confounds the blood transcriptome;
- disease-complication subgroups that change the comparison being made;
- duplicate longitudinal timepoints from the same participant, which would
  violate independence.

Per-cohort exclusions were applied from each series' own metadata. **They were not
independently verified against each source study's own quality control** — a
limitation retained in the manuscript.

## Processing differences that matter

The cohorts are **not** a harmonised collection. Three differences carry through
into the results:

**Platform generation and identifiers.** Series span several platform
generations. Gene identifiers were harmonised to current HGNC symbols before any
cross-cohort comparison, because symbol vintage differs between series; this is a
scientific step, not a clerical one. Two genes that rank among the highest before
harmonisation are identifier artefacts.

**Available differential-expression methods.** Four methods were run where the
data permit. Two cohorts support only two methods (see the `DE methods` column);
count-based methods require count matrices, which not every series provides.

**Attachable covariates.** GSE280402's sample titles are not joinable to its
count-matrix columns, so no covariates can be attached; its group sizes come from
the stage-6 report rather than from a per-sample covariate file. Two cohorts have
no sex or age metadata at all, which bounds the nested cross-validation analysis.

## Cohort-specific limitations

| Cohort | Limitation |
|---|---|
| GSE184050 | GEO tissue field reads only "peripheral blood"; whole-blood status is not established. Its removal is reported for every primary result |
| GSE280402 | sample titles not joinable to count-matrix columns; no covariates attachable |
| GSE185011 | PBMC, not whole blood; sensitivity analysis only, never pooled |
| GSE221521 | the most influential cohort under leave-one-out; removing it multiplies discoveries tenfold and replaces ~90% of the list |
| GSE154881, GSE153315 | smallest cohorts (10 and 30 samples); cannot detect anything at genome-wide significance at any plausible effect size |

Group sizes are highly unequal — from 130 samples down to 10 — and the cohort with
the largest case group (74 T2D) is not the cohort with the most samples. This
drives much of what follows in the results.

## Data access

All series are public. Accessions link to GEO above. Raw archives are **not**
redistributed in this repository; see
[`data_availability.md`](data_availability.md).
