# Reproducibility of whole-blood transcriptomic signals in type 2 diabetes

A cross-cohort analysis of seven public whole-blood cohorts (456 samples) asking
how much of an apparent transcriptomic signal for type 2 diabetes (T2D) survives
changing the analytical choices — and how far long non-coding RNAs (lncRNAs) can
be tested at all in the data that exist.

This repository holds the analysis code, cohort metadata, committed analytical
outputs and the documentation needed to understand and re-verify the study.

**Status.** The analysis is complete. The manuscript reporting it is **not
published and not accepted**; no journal, DOI or publication date is asserted
anywhere in this repository, because none exists.

---

## Contents

[What the study asks](#what-the-study-asks) ·
[Dataset and cohorts](#dataset-and-cohorts) ·
[Analytical workflow](#analytical-workflow) ·
[Main findings](#main-findings) ·
[Interpretation and limitations](#interpretation-and-limitations) ·
[Repository structure](#repository-structure) ·
[Figures and tables](#figures-and-tables) ·
[Verifying the results](#verifying-the-results) ·
[Software and environment](#software-and-environment) ·
[Data availability](#data-availability) ·
[Code availability](#code-availability) ·
[Citing this work](#citing-this-work) ·
[Licence](#licence) ·
[Contact](#contact)

## What the study asks

Public transcriptomic archives make cross-study reanalysis cheap, and multi-cohort
expression studies reporting candidate biomarkers are now common. What is reported
far less often is **how much of a conclusion depends on the analytical choices made
along the way**: which differential-expression method was used, which replication
criterion was applied, which cohorts happened to be available, how gene identifiers
were reconciled across platform generations, and whether blood-cell composition was
adjusted for.

Each of those is a defensible choice, and each can move a gene list.

This study measures those dependencies on a concrete published question — whether
whole blood carries a reproducible lncRNA signal for T2D — and uses the lncRNA
biotype as a deliberate stress test, because its annotation is sparser and less
stable than that of protein-coding genes, so coverage and identifier effects that
are marginal for coding genes become dominant.

**Objectives.** Three questions, stated in full in
[`docs/research_questions.md`](docs/research_questions.md):

1. Does extending a replication-focused cross-study analysis to the full lncRNA
   biotype reveal signal comparable to that reported for protein-coding genes?
2. Does a recently proposed three-lncRNA blood biomarker panel show any
   cross-cohort support in independent public data?
3. How much of any apparent answer survives changing the analytical choices, and
   can the replication criteria in common use be characterised well enough to say
   which should be trusted? **This is the study's main contribution.**

## Dataset and cohorts

| | |
|---|---|
| Primary analysis | **7 public whole-blood cohorts, 456 samples (239 T2D, 217 control)** |
| Sensitivity analysis | GSE185011 (PBMC, 10 samples), never pooled with whole blood |
| Series assembled in total | 8 public GEO series (466 samples) before the tissue split |
| Data source | NCBI GEO, all public; no new data were generated |
| Design | binary case–control, secondary analysis of primary expression data |

The cohorts were **not collected under a single harmonised protocol**. They differ
in platform, processing and available covariates, and group sizes range from 130
samples down to 10. One cohort's tissue field reads only "peripheral blood"
(GSE184050), and its removal is reported for every primary result.

Per-cohort accessions, sample counts, platforms and caveats:
[`docs/cohorts_and_samples.md`](docs/cohorts_and_samples.md). Design rationale:
[`docs/study_design.md`](docs/study_design.md).

## Analytical workflow

```
public GEO series
  |- expression preparation and QC
  |- gene annotation and biotype assignment (GENCODE v44) -> lncRNA testability
  |- per-cohort differential expression (four methods where the data permit)
  |- cross-cohort synthesis
  |    |- published Stouffer-with-concordance criterion, four variants
  |    \- fixed-effect inverse-variance synthesis
  |- statistical calibration (genomic inflation) and power/sensitivity
  |- simulation benchmarking of the replication criteria (1,000 replicates)
  |- cell-composition assessment (xCell enrichment scores)
  |- leave-one-cohort-out stability classification
  |- signature-quality benchmarking against matched and selection-aware nulls
  |- functional enrichment against the evaluable-gene background
  \- promoter motif scan against two distinct backgrounds
```

What each step does, why, and how to interpret its output:
[`docs/analytical_workflow.md`](docs/analytical_workflow.md). Statistical detail:
[`docs/statistical_methods.md`](docs/statistical_methods.md).

## Main findings

Every figure below is re-derived from a committed output by
[`scripts/manuscript/validate_manuscript_numbers.py`](scripts/manuscript/validate_manuscript_numbers.py).
The qualifications are part of the findings, not caveats bolted on.

- **No gene reaches genome-wide significance** under the published
  Stouffer-with-concordance criterion, in any of its four variants (0 of 15,096
  evaluable genes: 13,220 protein-coding, 984 lncRNA). The p-value distribution
  shows no global inflation (λ = 1.08). **λ describes the marginal p-value
  distribution; it is not evidence of false-discovery control.**

- **A more sensitive fixed-effect synthesis does return significant genes** — 99
  protein-coding and 7 lncRNA — but **no gene in any track met the pre-specified
  *highly stable* criterion** (significant in the full analysis and in all seven
  leave-one-cohort-out analyses, effect within ±25%). **60 distinct protein-coding
  genes and one lncRNA (BAIAP2-DT)** met the weaker *moderately stable* criterion
  (≥5 of 7). **Moderate stability is not replication**: removing the single most
  influential cohort multiplies discoveries tenfold and replaces about 90% of the
  list.

- **Replication criteria are not interchangeable.** In a 1,000-replicate simulation
  under cohort-specific confounding, the empirical false-discovery rate was
  **0.579** for fixed-effect synthesis, **0.414** for Stouffer integration and
  **0.142** for the directional-concordance gate — the last with a 95% confidence
  interval of **0.011–0.579**. **None of these demonstrates control at a nominal 5%
  level.** Under a complete null, applying Benjamini–Hochberg within coverage
  stratum raised the family-wise error rate roughly fourfold against the global
  variant (0.216 vs 0.064 fixed-effect; 0.219 vs 0.051 Stouffer).

- **Cell composition is the dominant alternative explanation.** Adjustment removes
  **75–98%** of within-cohort signal and leaves eight stable protein-coding genes.
  **xCell outputs are enrichment scores, not measured cell fractions**, and this
  analysis cannot separate altered transcription within a cell type from an altered
  mixture of cell types.

- **The lncRNA conclusion is limited by testability, not by a demonstrated
  biological null.** Only **984 lncRNAs** are measurable in at least three
  whole-blood cohorts and **94** in all seven, against 13,220 protein-coding genes.
  **745 of the 984 (75.7%)** fall below the six-cohort coverage the
  directional-concordance gate requires before it can declare any gene. **No lncRNA
  positive control was available**, so the lncRNA arm has no demonstrated
  sensitivity floor. *A transcript that could not be evaluated is not a transcript
  shown to be irrelevant.*

- **Signature transfer does not hold across cohorts.** The cross-cohort assessment
  rests on **624 transfer rows spanning 42 ordered cohort pairs** (~14.9 rows per
  pair), the whole-blood, unadjusted, cross-cohort subset of the 1,312 rows in
  `cross_cohort_transfer.csv`. **These rows are statistically dependent** — the same
  signature and the same target cohort recur across them — so they are summarised
  at pair level and are **not** 624 independent validations. An exact binomial test
  on them would be invalid and is not reported.

- **Two exploratory findings, both explicitly hypothesis-generating.** The 60-gene
  set is enriched for neutrophil/secretory-granule components (specific granule
  lumen, 5 genes, 18.1-fold, BH 4.9×10⁻⁴), but this is **not independent
  replication** — it shares two genes with this study's own neutrophil positive
  control, and removing them leaves 1 of 18 terms significant. A promoter motif scan
  applying no background model returns 90 motif–gene pairs, yet **no motif is
  enriched against real promoters**, so the analysis **establishes no
  transcription-factor binding and no regulatory mechanism**. NR1H4, one of the
  implicated factors, is at **0.00 TPM in whole blood** and ranks last of 54 GTEx
  tissues.

- **One positive control failed.** TXNIP, the strongest expected biological control,
  was not recovered. This bounds what the pipeline is demonstrated to detect.

Detail with full numbers: [`docs/results_summary.md`](docs/results_summary.md).

## Interpretation and limitations

**What the study supports.** That the published criterion returns no significant
gene in these data, with the effect sizes at which that null is informative
quantified. That each analytical choice moves the result by a measured amount.
That the replication criteria differ measurably in error behaviour under known
truth. That a measured fraction of the lncRNA track is testable at all. That a
measured fraction of apparent signal is attributable to cell composition.

**What it does not support.** Causation or mechanism — there is no perturbation and
no functional assay. Replication. Biological absence: power is 0.048 at a 1.20-fold
change, so non-detection is frequently uninformative. Resolution of the
cell-composition confound, which is measured rather than removed. Transcript-level
conclusions beyond the single cohort with transcript resolution. Prospective
inference: **this study is not prospectively registered** and nothing in it should
be described as such.

Fifteen limitations are stated in full, none omitted, in
[`docs/interpretation_and_limitations.md`](docs/interpretation_and_limitations.md).
The headline ones: cell composition is measured and not resolved; power is low for
small effects; lncRNA coverage is severely restricted; no lncRNA positive control
exists; one biological positive control failed; the granule enrichment is not
independent of this study's own positive control; the motif analysis is
sequence-level only.

## Repository structure

| Where | What |
|---|---|
| [`docs/`](docs/) | the scientific documentation — start at [`docs/README.md`](docs/README.md) |
| [`docs/manuscript_revised.md`](docs/manuscript_revised.md) | the canonical manuscript |
| [`scripts/`](scripts/) | all analysis code, organised by analysis step — see [`scripts/README.md`](scripts/README.md) |
| [`data/`](data/) | cohort metadata and processed matrices — see [`data/README.md`](data/README.md) |
| [`results/`](results/) | committed analytical outputs — see [`results/README.md`](results/README.md) |
| [`tests/`](tests/) | test suites and verification gates — see [`tests/README.md`](tests/README.md) |
| `00_fetch_reference.py` … `05_generate_figures.py`, `main.nf` | the Nextflow-orchestrated reference-preparation and cohort-assembly pipeline |
| [`requirements.txt`](requirements.txt) | pinned Python dependencies for the `00-05_*.py` pipeline |
| [`docs/R_DEPENDENCIES.md`](docs/R_DEPENDENCIES.md) | the R packages, and the two gaps that bound R-side reproducibility |
| [`docs/archive/`](docs/archive/) | superseded documents, retained and labelled, not current science |

`docs/` separates the scientific documentation from the project's internal
development records, and `docs/README.md` states which is which. The internal
records are retained deliberately — several are read by the verification gates at
run time — but they are **not** part of the scientific account and should not be
read as such.

## Figures and tables

Seven main figures, 24 supplementary figures, 7 main tables and 10 supplementary
tables. Each one's label, what it shows, the file that holds it, and the analysis
that produced it are listed in
[`docs/figure_guide.md`](docs/figure_guide.md), generated from the provenance
registry so it cannot drift.

Note that two figure sets exist and should not be confused: the manuscript's
figures live under `results/revised/`, while `data/figures/Fig1…Fig4` are
diagnostics emitted by the `main.nf` pipeline and are not manuscript figures.

## Verifying the results

The quickest meaningful check needs only `pandas`, `numpy` and `scipy`, downloads
nothing, and re-derives every numerical claim from the committed outputs:

```bash
python scripts/manuscript/validate_manuscript_numbers.py
# -> 87 of 87 numerical claims traced to a committed output
```

This has been run in a clean virtual environment with library versions *newer* than
those pinned, and passes. Four further gates check internal consistency, the
rendered documents, the public-facing claims, and that the documentation describes
one completed study rather than its own editorial history:

```bash
python scripts/manuscript/check_manuscript_consistency.py    # 22 of 22 checks
python scripts/manuscript/qc_rendered_documents.py           # 42 of 42 checks
python scripts/manuscript/check_repository_integrity.py      # 69 of 69 checks
python scripts/manuscript/scan_historical_language.py        # 0 findings
```

`check_repository_integrity.py --self-test` verifies that the integrity checker
actually catches the claims it is supposed to catch and spares the study's own
denials — a checker that passes everything would prove nothing.

**Re-running the full analysis from raw data is a larger undertaking, and has not
been verified end to end.** It needs R with Bioconductor, the Hobotnica and xCell
packages, Nextflow and a JDK, plus roughly 550 MB of GEO downloads. Two specific
blockers bound what the R side can reproduce: Hobotnica's upstream commit is
recorded nowhere, and no R version or `renv.lock` exists. Both are stated in
[`docs/R_DEPENDENCIES.md`](docs/R_DEPENDENCIES.md), and the five distinct levels of
reproducibility this repository does and does not reach are set out in
[`docs/reproducibility.md`](docs/reproducibility.md). **Please read that before
assuming a command will work.**

## Software and environment

| | |
|---|---|
| Python | **3.10.12**; direct dependencies pinned in [`requirements.txt`](requirements.txt) (pandas 2.3.3, numpy 2.2.6, scipy 1.15.3, statsmodels 0.15.0, matplotlib 3.10.9, requests 2.34.2) |
| R | version **not recorded** — a known gap; packages listed in [`docs/R_DEPENDENCIES.md`](docs/R_DEPENDENCIES.md) |
| Bioconductor | edgeR, limma, DESeq2, GSVA, sva — release not recorded |
| CRAN | rsvd |
| Third-party R | Hobotnica, xCell, xCell2 — fetched at install time, not vendored |
| Workflow | Nextflow + JDK ≥17 for the `main.nf` pipeline |

`requirements.txt` pins only the `00-05_*.py` pipeline's dependencies; the
`scripts/` steps additionally need `python-docx`, `xlsxwriter` and `pypdf`. The
pins are specific to Python 3.10 and do **not** install on Python ≥3.13. Full
detail, including every known gap:
[`docs/software_environment.md`](docs/software_environment.md).

## Data availability

All primary data are public and are **not redistributed here**. The eight source
GEO series are listed with their accessions in
[`docs/data_availability.md`](docs/data_availability.md) and
[`docs/cohorts_and_samples.md`](docs/cohorts_and_samples.md).

Processed per-cohort expression matrices and sample metadata are included under
`data/processed/`. Raw archives and large external reference files (GENCODE GTF,
HGNC complete set, promoter FASTA, GO OBO, Reactome and KEGG tables) are fetched by
the pipeline rather than committed; their URLs, versions and sha256 checksums are
recorded in the provenance files named in `docs/data_availability.md`.

Promoter sequences **are** committed, so the motif step reproduces offline. Six of
the nine were not archived by the run that first produced them and were re-fetched;
the serving Ensembl release is unrecoverable, and that is stated as Limitation 13.

## Code availability

This repository contains the analysis code for the work described above, released
under the [MIT licence](LICENSE).

**What is here.** The `00-05_*.py` / `main.nf` reference-preparation and
cohort-assembly pipeline; every analysis step under `scripts/` (differential
expression, cross-cohort synthesis, power, deconvolution, stability and simulation,
signature benchmarking, enrichment, motif analysis); the verification gates; and
the committed analytical outputs each reported number is derived from.

**What is not here.** Hobotnica, xCell and xCell2 are third-party R packages,
fetched at install time rather than vendored. Hobotnica in particular is **not**
redistributed: its upstream `DESCRIPTION` declares MIT while its `LICENSE` file is
GPL-2, and that inconsistency is not this project's to resolve by redistributing
the code. The MIT licence on this repository covers **this project's own code only**
and does not clear third-party licensing obligations.

**What remains open.** No DOI has been minted for this repository or its
outputs. No R version, `renv.lock` or `sessionInfo()` is recorded, so the
Bioconductor side of the environment is not reconstructible from this
repository alone. Hobotnica itself **is** pinned, by commit rather than by
version: `scripts/setup/install_hobotnica.sh` fetches
`6e2941ec7225a390c3985c40b7a3fb5b47279f18` and verifies two source checksums
before installing.

## Citing this work

The manuscript reporting this analysis is **not yet published**, and no preprint
DOI has been registered. No journal, DOI or publication date is asserted here,
because none exists. Please cite the repository; see
[`CITATION.cff`](CITATION.cff).

Prior work this study builds on and assesses:

- Tkachenko AA, Tonyan ZN, Nasykhova YA, *et al.* Cross-study meta-analysis of blood
  transcriptomes in type 2 diabetes. *Int J Mol Sci* 2025;26(24):12046.
  <https://doi.org/10.3390/ijms262412046>
- Wang *et al.* (2026), *PLOS One*. <https://doi.org/10.1371/journal.pone.0345359>

## Licence

[MIT](LICENSE), covering this project's own code and documentation. Third-party
dependencies carry their own licences and are not relicensed by it — see
[Code availability](#code-availability) for the Hobotnica licensing conflict in
particular. The GEO data are subject to their originating studies' terms and are
not redistributed here.

## Contact

Questions about the analysis or the repository: open an issue on this repository,
or contact the corresponding author. Contributor guidance, including how the
verification gates are expected to be used, is in
[`CONTRIBUTING.md`](CONTRIBUTING.md).

## Scope and honest limits

This is a **secondary analysis of public data**. It generated no new samples, ran no
experimental validation, and introduces no new statistical method or software tool.
Its contribution is the systematic measurement of how the reported conclusions move
under cohort, method, cell-composition and identifier choices — not a biomarker
discovery, and not a new methodology.

The study reports a **null primary result with quantified sensitivity**. It does not
establish a reproducible whole-blood lncRNA biomarker signature for T2D, and it does
not show that no such signature exists.
