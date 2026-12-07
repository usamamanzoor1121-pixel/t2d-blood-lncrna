# Data

**No raw data are redistributed here.** All source series are public; download them
from GEO by accession. See
[`../docs/data_availability.md`](../docs/data_availability.md) for the full
statement and [`../docs/cohorts_and_samples.md`](../docs/cohorts_and_samples.md)
for per-cohort detail.

## What is in this directory

| Path | Contents | Tracked? |
|---|---|---|
| `processed/` | per-cohort harmonised `{gene × sample}` expression matrices and sample metadata, one pair per accession | **yes** |
| `reference/` | GENCODE biotype table, HOCOMOCO motifs, promoter sequences | partly — see below |
| `tables/` | first-pass DE and meta-analysis outputs from the original pipeline | yes |
| `figures/` | first-pass figures from the original pipeline | yes |
| `raw/` | downloaded GEO archives | **no** — git-ignored |

## Reference files

Committed:

- the GENCODE-derived gene→biotype table;
- **promoter sequences**, committed deliberately so the motif analysis reproduces
  offline without network access. Six of nine original sequences were not archived
  by the first-pass run and were re-fetched; the serving Ensembl release is
  unrecoverable, which is a stated limitation.

Not committed, fetched by the pipeline: the GENCODE GTF, the HGNC complete set, the
GO OBO file, and the KEGG pathway lists. These are large, versioned upstream, and
better obtained from source than mirrored here.

## A note on `tables/` and `figures/`

These hold **first-pass** outputs from the original pipeline. They are retained
because that pipeline is still executable and its reference-fetch and
cohort-parsing steps feed the current workflow.

They are **not** the results the manuscript reports. The completed study's outputs
are under `results/revised/` — see [`../results/README.md`](../results/README.md).
Do not read `data/tables/` as the study's findings.

## Provenance

Sample counts and group composition derive from each series' own metadata, and the
authoritative assembled table is
`results/revised/stage10/table_01_cohorts.csv` — which the verification gate reads.
If `data/processed/*_meta.csv` and that table ever disagree, the table is correct.

## Privacy

All data are public, de-identified human gene expression measurements. Ethical
approval and participant consent were obtained by the original studies. No
identifiable participant information is present in this repository.
