# Proposed replacement for the public README's reproduction section

Draft only. **Not applied** to the public repository, which this audit did not
touch — and this working repository has no remote through which it could.

---

## Reproducing this analysis

This repository contains **two phases**. The distinction matters: the second
phase is what the manuscript reports, and it supersedes the first wherever
they disagree.

### Phase 1 — the original analysis

Seven numbered scripts (`00_fetch_reference.py` … `05_generate_figures.py`)
orchestrated by `main.nf`. Dependencies pinned in `requirements.txt`.

> **Python version.** These pins require **Python 3.10.12**. They do not
> install on Python 3.13 or later: `numpy==2.2.6` has no wheel for those
> versions and fails to build from source. Use a 3.10 interpreter.

### Phase 2 — the revision

The revision re-derives every per-cohort estimate from primary expression
matrices and adds the analyses the manuscript reports: four
differential-expression methods, HGNC identifier harmonisation,
cell-composition deconvolution, signature-quality benchmarking, a
1,000-replicate simulation of replication criteria, leave-one-cohort-out
stability classification, functional enrichment, and a promoter-motif
re-analysis.

It lives under `scripts/` organised by analysis stage, with `tests/` covering
each stage, and needs **both Python and R**:

- Python: see `requirements-revision.txt`.
- R: see `R_DEPENDENCIES.md` — includes Bioconductor (edgeR, limma, DESeq2,
  GSVA, sva) and the third-party Hobotnica and xCell packages.

### Verifying the manuscript's numbers without re-running anything

Every numerical claim in the manuscript is re-derived from committed outputs
by a single gate, which needs only pandas, numpy and scipy:

```
python scripts/manuscript/validate_manuscript_numbers.py
```

It reports `89 of 89 numerical claims traced to a committed output` and exits
non-zero if any claim cannot be traced. It has been confirmed to pass in a
clean virtual environment with library versions *newer* than the pins, so this
check does not depend on reconstructing the original environment.

### What is not redistributed

Raw GEO data are not redistributed. All eight source series are public and are
tabulated with their accessions in Table 1 of the manuscript and in
`results/revised/stage10/table_01_cohorts.csv`. Large reference files (GTF,
HGNC complete set, promoter FASTA, GO OBO) are fetched by the pipeline rather
than committed.
