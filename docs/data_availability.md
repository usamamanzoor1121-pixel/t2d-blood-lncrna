# Data availability

## Summary

| Category | Status |
|---|---|
| Raw GEO series | **public, not redistributed here** — download from GEO by accession |
| Processed per-cohort matrices | **included** under `data/processed/` |
| Cohort metadata and sample counts | **included** — `results/revised/stage10/table_01_cohorts.csv` |
| Analytical outputs needed to verify the reported numbers | **included and tracked** under `results/revised/` |
| Large reference files (GENCODE GTF, HGNC set, promoter FASTA, GO OBO) | **not included** — fetched by the pipeline |
| Promoter sequences used in the motif analysis | **included**, so that step reproduces offline |
| New primary data | **none** — this study generated no new samples |

## Source data

All primary data are public. The eight series:

| Accession | Tissue as reported | n | Role |
|---|---|---:|---|
| [GSE181143](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE181143) | whole blood | 130 | primary |
| [GSE221521](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221521) | Blood | 124 | primary |
| [GSE114192](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114192) | whole blood | 88 | primary |
| [GSE184050](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184050) | peripheral blood | 58 | primary; tissue ambiguous |
| [GSE153315](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153315) | Whole Blood | 30 | primary |
| [GSE280402](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280402) | whole blood | 16 | primary; no attachable covariates |
| [GSE154881](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154881) | Blood | 10 | primary |
| [GSE185011](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE185011) | PBMC | 10 | **sensitivity only, never pooled** |

Primary analysis: the seven whole-blood cohorts, **456 samples (239 T2D, 217
control)**. Per-cohort detail and caveats:
[`cohorts_and_samples.md`](cohorts_and_samples.md).

**Why raw data are not redistributed.** The series are already publicly available
from GEO under their own terms, and redistributing copies would create a second,
unversioned source of truth. Download them by accession.

## Reference resources used

| Resource | Use | Included? |
|---|---|---|
| GENCODE v44 | gene biotype assignment | no — fetched |
| HGNC complete set | identifier harmonisation | no — fetched |
| HOCOMOCO v11 | promoter motif scan | no — fetched |
| Promoter sequences (2.2 kb) | motif scan inputs | **yes** — committed, so the step reproduces offline. Six of nine promoter sequences were not archived by the run that first produced them and were re-fetched; the serving Ensembl release is unrecoverable |
| GO / Reactome (`go-basic.obo`) | enrichment | no — fetched |
| GTEx v8 median TPM by tissue | transcription-factor expression check | no — retrieval manifest committed at `results/revised/stage9/tf_evidence_fetch_manifest.csv` |

## Analytical outputs included

The **17 output files** that the numerical gate re-derives every manuscript claim
from are all committed **and tracked in version control**. They are listed with
sizes in [`../results/README.md`](../results/README.md).

Several large intermediates are deliberately **not** tracked — among them
`de_long.csv.gz`, `gene_identity_map.csv.gz`, the `meta_C_combined` and
`__no_GSE184050` variants, `leave_one_out_full.csv.gz`, and the Hobotnica
checkpoints. None of them is a gate input; they are regenerable from the committed
inputs, and committing them would add hundreds of megabytes without adding
verifiability.

## Restrictions

**None of the data used here is restricted, licensed or personally
identifiable.** The source series are public, de-identified human gene expression
data. Ethical approval and participant consent were obtained by the original
studies; no additional institutional review was required for this secondary
analysis, and the authors had no access to identifiable participant information.

## What is not available

- **Raw sequencing reads or arrays** beyond what GEO itself serves.
- **Clinical severity metadata** (HbA1c, disease duration, treatment) for most
  cohorts — unavailable in the source series, which is why the design is binary
  case–control.
- **Sex and age metadata** for two cohorts, which bounds the nested
  cross-validation analysis.
- **Transcript-level quantification** for all but one cohort.
- **The serving Ensembl release** for the six re-fetched promoter sequences.

These are stated because they bound the conclusions, not as a disclaimer.

## Code availability

See the Data and code availability section of the
[root README](../README.md) and [`reproducibility.md`](reproducibility.md). The code
in this repository is MIT-licensed (`LICENSE`). Readers should note the documented
gaps in the R environment and the Hobotnica provenance, recorded in
[`software_environment.md`](software_environment.md), which currently limit
independent re-execution.
