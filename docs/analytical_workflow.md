# Analytical workflow

Each step below states its scientific purpose, inputs, outputs and how to read the
output. Code locations are given as directories under `scripts/`; see
[`../scripts/README.md`](../scripts/README.md) for the file-level map.

The order is the scientific order, which is also the execution order. Nothing in
this document describes an analysis that was tried and abandoned; for those, see
the internal records listed in [`README.md`](README.md).

---

## 1. Expression preparation

**Purpose.** Turn eight heterogeneous GEO downloads into comparable
`{gene × sample}` matrices with joinable sample metadata.

**Inputs.** Raw GEO series archives (not redistributed; fetched by the pipeline).
**Code.** `scripts/setup/`, top-level `01_parse_cohorts.py`.
**Outputs.** `data/processed/<accession>_expr.csv`, `<accession>_meta.csv`.

**Interpretation.** These are the analysis inputs, not results. A sample present
here has survived the exclusions in
[`cohorts_and_samples.md`](cohorts_and_samples.md).

**Limitation.** One series (GSE280402) has sample titles that cannot be joined to
its count-matrix columns, so no covariates are attachable to it.

## 2. Gene annotation, biotype assignment and lncRNA testability

**Purpose.** Assign each gene a biotype from a single annotation release so that
"lncRNA" means the same thing in every cohort, and then measure **how many genes of
each biotype are actually measurable in how many cohorts**. This second part is a
result in its own right, not a preprocessing detail.

**Inputs.** GENCODE v44 annotation; HGNC complete set; the per-cohort matrices.
**Code.** `scripts/annotation/`, top-level `00_fetch_reference.py`.
**Outputs.** `results/revised/meta_analysis/gene_cohort_coverage.csv.gz`,
`results/revised/annotation/`.

**Interpretation.** `n_whole_blood_cohorts_measured` is the key column. A gene with
a value below a criterion's coverage requirement **cannot be declared by that
criterion**, whatever its effect size. This is what bounds the lncRNA conclusion.

**Limitation.** Identifier harmonisation can only reconcile identifiers that
resolve. A study-specific assembly identifier has no external referent and is
structurally unresolvable.

## 3. Per-cohort differential expression

**Purpose.** Estimate a per-cohort effect and standard error for every evaluable
gene, using more than one method so that method dependence can be measured.

**Inputs.** The per-cohort matrices and metadata.
**Code.** `scripts/differential_expression/` (R: DESeq2, limma, edgeR; plus a
Welch's t-test path).
**Outputs.** `results/revised/differential_expression/`.

**Interpretation.** Four methods are run **where the data permit** — count-based
methods need count matrices, which not every series provides, so two cohorts
support only two methods. A gene significant under one method and not another is
not an error; it is the method dependence this study measures.

## 4. Cross-cohort synthesis

**Purpose.** Combine per-cohort estimates two different ways, because the choice of
synthesis is one of the factors under test.

**Inputs.** Per-cohort effects and standard errors.
**Code.** `scripts/meta_analysis/`, top-level `02_meta_analysis_deg.py`.
**Outputs.** `results/revised/meta_analysis/meta_A_protein_coding.csv.gz`,
`meta_B_lncRNA.csv.gz`, `criterion_variant_summary.csv`,
`se_derivation_accounting.csv`, `original_vs_revised.csv.gz`.

Two procedures:

- **the published Stouffer-with-concordance criterion**, in four variants (global
  vs within-coverage-stratum correction, Stouffer vs fixed-effect, with and without
  the directional-concordance gate);
- **fixed-effect inverse-variance synthesis**, a more sensitive estimator, reported
  alongside rather than instead.

**Interpretation.** The two procedures give different answers, and that difference
is a finding. Read `criterion_variant_summary.csv` for the variant-by-variant
counts. `original_vs_revised.csv.gz` records what changed when identifiers were
harmonised.

## 5. Statistical calibration, power and sensitivity

**Purpose.** Establish whether the marginal p-value distribution is inflated, and
what effect sizes the design could have detected.

**Inputs.** The synthesis output and the per-cohort group sizes.
**Code.** `scripts/meta_analysis/` (calibration), `scripts/power_analysis/`.
**Outputs.** `results/revised/power/`.

**Interpretation.** **Genomic inflation (λ) and false-discovery control are
different properties.** λ = 1.08 says the marginal distribution is not inflated. It
says nothing about whether discoveries survive cohort-specific confounding — step 6
is what addresses that. Power figures state what the null does and does not
license: below roughly 1.3-fold the analysis is close to blind.

## 6. Simulation benchmarking of the replication criteria

**Purpose.** Characterise the replication criteria themselves under **known
truth**, which observed data cannot do.

**Inputs.** The observed per-cohort group sizes and standard-error distributions,
used to parameterise the simulation.
**Code.** `scripts/stage7/simulate_criteria.py`.
**Outputs.** `results/revised/stage7/simulation_performance.csv`.

**1,000 replicates** across eight scenarios, including a complete null
(`A_complete_null`) and cohort-specific confounding (`J_cohort_confounding`).
Deterministically seeded (`MASTER_SEED`, default 20261111, CLI-overridable).

**Interpretation.** These are **properties of the criteria under a known truth, not
findings about T2D**. Read `fdr`, `fdr_lo`, `fdr_hi` for the confounding scenario
and `fwer` for the complete null. The confidence intervals are wide and
overlapping; the ordering of the criteria is better supported than the values.

## 7. Cell-composition assessment

**Purpose.** Measure how much of the apparent signal is attributable to differing
blood-cell composition rather than to altered transcription within a cell type.

**Inputs.** The per-cohort matrices.
**Code.** `scripts/deconvolution/run_xcell.R`.
**Outputs.** `results/revised/deconvolution/`.

**Interpretation.** **xCell returns enrichment scores, not cell fractions.** They
are not absolute proportions and must not be reported as measured counts. The
analysis quantifies attenuation after adjustment; it **cannot resolve** the
confound, and adjustment was refused for three of eight cohorts on stated
statistical grounds.

## 8. Leave-one-cohort-out stability classification

**Purpose.** Test whether a significant gene depends on any single cohort.

**Inputs.** The synthesis output; the full analysis plus seven leave-one-out
analyses.
**Code.** `scripts/stage7/leave_one_out.py`.
**Outputs.** `results/revised/stage7/stability_classification.csv.gz`.

Three **pre-specified** classes, fixed in `stage7_design.md` before any
leave-one-out result existed:

| Class | Definition |
|---|---|
| *highly stable* | significant in the full analysis **and** all seven leave-one-out analyses, no sign change, pooled effect within ±25% |
| *moderately stable* | significant in ≥5 of 7 leave-one-out analyses, no sign change |
| *cohort-dependent* | <5 of 7, or any sign change |

**Interpretation.** The file is indexed by **gene–method row, not by gene**: a gene
qualifying under several methods contributes one row per method. Use
`canonical_id.nunique()` for distinct genes. **Moderate stability is not
replication** — it is survival of cohort removal, which is a weaker property.

## 9. Signature-quality benchmarking

**Purpose.** Assess whether a candidate gene set carries more information than
chance, against nulls that account for selection.

**Inputs.** Candidate gene sets; per-cohort matrices.
**Code.** `scripts/hobotnica/` (R; the Hobotnica package).
**Outputs.** `results/revised/hobotnica/` — `cross_cohort_transfer.csv`,
`nested_cv.csv`, `nested_cv_skipped.csv`, `common_gene_space_composition.csv`.

Four devices, reported separately because they answer different questions and only
two are free of selection circularity.

**Interpretation.** A chance-level H-score on the installed implementation is
**~0.501, not 0**, so H must be read against its own matched null and only within a
cohort. In `cross_cohort_transfer.csv`, the **624 whole-blood unadjusted
cross-cohort rows** (filter: `same_cohort == false`,
`target_tissue == whole_blood`, source also whole blood, `model == unadj`; 1,312
rows total in the file) comprise **42 ordered cohort pairs at ~14.9 rows per
pair**. **These rows are statistically dependent** — the same signature and the
same target cohort recur — so they are summarised at pair level and must not be
treated as independent observations.

## 10. Functional enrichment

**Purpose.** Ask whether the stability-filtered gene set is enriched for coherent
biology.

**Inputs.** The 60 moderately stable protein-coding genes; the evaluable-gene
background.
**Code.** `scripts/enrichment/`.
**Outputs.** `results/revised/stage8/` — `table_03_go_bp.csv`,
`table_05_go_cc.csv`, and the sensitivity grid.

**Interpretation.** The background is the **13,220 protein-coding genes actually
evaluable in the meta-analysis**, not the whole genome — using a genome background
would inflate enrichment. This step is **exploratory**. Its result is not
independent of this study's own positive controls, and the sensitivity grid shows
what happens when the shared genes are removed.

## 11. Promoter motif analysis

**Purpose.** Test a promoter motif interpretation against an appropriate
background.

**Inputs.** Promoter sequences (committed so the step reproduces offline);
HOCOMOCO v11.
**Code.** `scripts/motif/`, top-level `04_motif_analysis.py`,
`04b_motif_scan_remaining.py`.
**Outputs.** `results/revised/stage9/` — `motif_enrichment_results.tsv`,
`trackA_reproduction.tsv`.

Two backgrounds, deliberately: dinucleotide-preserving shuffles of the same
promoters, and 200 real promoters of whole-blood-expressed genes.

**Interpretation.** **The two backgrounds answer different questions and are not
interchangeable.** A shuffle comparison detects that a promoter is not random DNA,
which is true of any promoter. Motif occurrence **establishes no
transcription-factor or regulatory mechanism**, and a motif for a factor not
expressed in blood cannot support a regulatory claim about blood. Shuffles are
deterministically seeded per gene and replicate.

## 12. Manuscript verification

**Purpose.** Make every numerical claim in the manuscript re-derivable from a
committed output, as a gate rather than as documentation.

**Code.** `scripts/manuscript/`.
**Outputs.** The claim-to-evidence table is emitted on demand rather than kept
as a stored file, so it cannot go stale:
`python scripts/manuscript/validate_manuscript_numbers.py --dump claims.tsv`
writes one row per claim, giving the text required in the manuscript and the
committed output it was re-derived from.

```bash
python scripts/manuscript/validate_manuscript_numbers.py   # 87 of 87
python scripts/manuscript/check_manuscript_consistency.py  # 22 of 22
python scripts/manuscript/qc_rendered_documents.py         # 42 of 42
```

**Interpretation.** The gate establishes that a numeral in the text equals a value
re-derived from a committed file. It does **not** establish that the analysis
producing that file was the right analysis, nor that the sentence around the
numeral draws a warranted conclusion.
