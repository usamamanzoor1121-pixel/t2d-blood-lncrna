# Analysis code

Organised by analysis step. The directory names follow the scientific workflow in
[`../docs/analytical_workflow.md`](../docs/analytical_workflow.md); read that first
if you want to know *why* a step exists.

**Paths have deliberately not been reorganised.** The verification gates read
specific paths under `results/`, and `scripts/manuscript/validate_manuscript_numbers.py`
reads the pre-specified stability thresholds from `docs/stage7_design.md` at run
time. Renaming directories for tidiness would break verification for no scientific
gain.

## Final workflow — these produce the reported results

| Directory | Workflow step | Language |
|---|---|---|
| `setup/` | environment and input preparation | Python, shell |
| `annotation/` | GENCODE biotype assignment, identifier harmonisation | Python |
| `metadata/` | cohort and per-sample metadata assembly | Python |
| `differential_expression/` | per-cohort DE: DESeq2, limma, edgeR, Welch | **R** |
| `meta_analysis/` | cross-cohort synthesis, criterion variants, calibration | Python |
| `power_analysis/` | power and minimum detectable effect | Python |
| `deconvolution/` | xCell cell-composition analysis (enrichment scores, not measured cell fractions) | **R** |
| `hobotnica/` | signature quality, nested CV, cross-cohort transfer | **R** |
| `stage7/` | leave-one-cohort-out stability; criterion simulation | Python |
| `enrichment/` | GO / Reactome enrichment and sensitivity grid | Python |
| `motif/` | promoter motif scan and background comparison | Python |
| `lib/` | shared helpers | Python, R |
| `manuscript/` | manuscript build and the verification gates | Python |

The directory named `stage7/` holds two distinct scientific steps — stability
classification and the criterion simulation. The name is historical; the contents
are current and are part of the final workflow.

## Top-level scripts — the first-pass pipeline

`00_fetch_reference.py` … `05_generate_figures.py`, with `main.nf` and
`nextflow.config`, are the **original** pipeline. They remain executable and are
retained because the reference-fetch and cohort-parsing steps are still inputs to
the current workflow.

They do **not** on their own reproduce the reported results: the completed study's
per-cohort differential expression, cross-cohort synthesis, stability, simulation,
deconvolution, enrichment and motif analyses all live under `scripts/`. If you run
only `main.nf`, you have run the first pass, not the study.

## Verification gates

```bash
python scripts/manuscript/validate_manuscript_numbers.py    # 87 of 87 claims
python scripts/manuscript/check_manuscript_consistency.py   # 22 of 22 checks
python scripts/manuscript/qc_rendered_documents.py          # 42 of 42 checks
python scripts/manuscript/audit_cross_section_consistency.py
python scripts/manuscript/audit_figure_legends.py
```

The first needs only pandas, numpy and scipy, downloads nothing, and is the fastest
meaningful check that the repository's numbers are internally sound. It accepts
`--manuscript <path>` to validate any manuscript variant against the same claim
set, and `--dump <tsv>` to emit the full claim-to-evidence table.

## Execution order

See [`../docs/reproducibility.md`](../docs/reproducibility.md). There is **no single
command that runs everything**, and the environment gaps that currently prevent a
clean-environment full run are listed there.
