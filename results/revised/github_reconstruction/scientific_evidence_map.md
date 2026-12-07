# Scientific evidence map

Every major scientific statement in the public documentation, its authoritative
source, the code that produced it and where it is now documented. Built before the
documentation was written, and used to write it.

**Authority rule applied throughout:** the committed analytical output is
authoritative for a value; the manuscript is authoritative for wording and
framing; the code is checked against both. Where the task brief supplied a number,
it was verified against the output before use — all verified exactly, with one
needing clarification of scope (the 624 transfer rows, row 11).

| # | Scientific topic | Authoritative source | Relevant code | Relevant output | Public destination |
|---|---|---|---|---|---|
| 1 | 7 whole-blood cohorts, 456 samples, 239 T2D / 217 control | `results/revised/stage10/table_01_cohorts.csv` (gate input) | `scripts/metadata/` | same | `docs/cohorts_and_samples.md` (generated from the CSV), README, `docs/study_design.md` |
| 2 | eight series total = 466 samples; PBMC held out | same | same | same | `docs/cohorts_and_samples.md`, `docs/data_availability.md` |
| 3 | per-cohort platform, tissue label, DE-method count, caveats | same (`tissue_as_reported`, `n_de_methods`, `note`) | `scripts/metadata/` | same | `docs/cohorts_and_samples.md` |
| 4 | gene biotype assignment, GENCODE v44 | `results/revised/annotation/` | `scripts/annotation/`, `00_fetch_reference.py` | same | `docs/analytical_workflow.md` §2 |
| 5 | 984 lncRNA at k≥3; 94 at k=7; 13,220 protein-coding; 1.8% vs 40.7% retention | `meta_analysis/gene_cohort_coverage.csv.gz`; `hobotnica/common_gene_space_composition.csv` | `scripts/annotation/`, `scripts/meta_analysis/` | same | README, `docs/results_summary.md` §1, §9 |
| 6 | 745 of 984 (75.7%) below six-cohort coverage | `gene_cohort_coverage.csv.gz` | `scripts/meta_analysis/` | same | README, `docs/results_summary.md` §4, §9 |
| 7 | four DE methods where data permit | `results/revised/differential_expression/`; `methods_not_meta_analysable.csv` | `scripts/differential_expression/run_de_methods.R` | same | `docs/analytical_workflow.md` §3, `docs/statistical_methods.md` |
| 8 | 0 of 15,096 significant under the published criterion, all four variants | `meta_analysis/criterion_variant_summary.csv` | `scripts/meta_analysis/` | same | README, `docs/results_summary.md` §2 |
| 9 | λ = 1.08; **calibration ≠ FDR control** | synthesis output; wording from manuscript §3.2 | `scripts/meta_analysis/` | `meta_A_protein_coding.csv.gz` | README, `docs/results_summary.md` §2, `docs/statistical_methods.md`, `docs/interpretation_and_limitations.md` |
| 10 | power 0.048 at d=0.3; 0.678 at d=0.5 | `results/revised/power/` | `scripts/power_analysis/` | same | `docs/results_summary.md` §2, `docs/statistical_methods.md` |
| 11 | **624 transfer rows, 42 ordered pairs, ~14.9 per pair — DEPENDENT** | `hobotnica/cross_cohort_transfer.csv` | `scripts/hobotnica/cross_cohort_transfer.R` | same | `docs/results_summary.md` §7, `docs/statistical_methods.md`, `docs/analytical_workflow.md` §9 |
| 12 | 0 highly stable; 60 distinct protein-coding + BAIAP2-DT moderately stable; 82 gene–method rows | `stage7/stability_classification.csv.gz`; thresholds in `docs/stage7_design.md` | `scripts/stage7/leave_one_out.py` | same | README, `docs/results_summary.md` §3 |
| 13 | 8 adjusted-model stable protein-coding genes (+12 outside both tracks) | same (`model == adj-PC1+PC2`) | same | same | `docs/results_summary.md` §3, §5 |
| 14 | removing GSE221521 multiplies discoveries tenfold, replaces ~90% | `stability_classification.csv.gz` (`most_influential_cohort`) | same | same | README, `docs/results_summary.md` §3 |
| 15 | simulation FDR under confounding: 0.579 / 0.414 / 0.142; CI 0.011–0.579 | `stage7/simulation_performance.csv` (scenario `J_cohort_confounding`) | `scripts/stage7/simulate_criteria.py` | same | README, `docs/results_summary.md` §4, `docs/statistical_methods.md` |
| 16 | complete-null FWER 0.216 / 0.219 vs 0.064 / 0.051 | same (scenario `A_complete_null`) | same | same | README, `docs/results_summary.md` §4 |
| 17 | 1,000 replicates; deterministically seeded | same (`n_reps`); `MASTER_SEED` in source | same | same | `docs/analytical_workflow.md` §6, `docs/reproducibility.md` |
| 18 | 75–98% attenuation; coding 88.0%, non-coding 89.7%; refused for 3 of 8 cohorts | `results/revised/deconvolution/` | `scripts/deconvolution/run_xcell.R` | same | README, `docs/results_summary.md` §5 |
| 19 | **xCell = enrichment scores, not cell fractions** | manuscript §2.6 and Limitation 12 | `scripts/deconvolution/` | — | README, `docs/statistical_methods.md`, `docs/interpretation_and_limitations.md` |
| 20 | two top candidates were identifier artefacts; named candidates not significant; LINC02044 not evaluable | `meta_analysis/original_vs_revised.csv.gz` | `scripts/annotation/`, `scripts/meta_analysis/` | same | `docs/results_summary.md` §6 |
| 21 | chance-level H ≈ 0.501, not 0 | `tests/test_hobotnica_reference.R`; manuscript §3.6 | `scripts/hobotnica/hobotnica_core.R` | `hobotnica/` | `docs/results_summary.md` §7, `docs/statistical_methods.md` |
| 22 | nested CV possible in only 3 cohorts | `hobotnica/nested_cv.csv`, `nested_cv_skipped.csv` | `scripts/hobotnica/nested_cv.R` | same | `docs/results_summary.md` §7, `docs/interpretation_and_limitations.md` L15 |
| 23 | TXNIP positive control **failed** | manuscript §3.7; `scripts/stage7/positive_controls.py` | same | `results/revised/stage7/` | README, `docs/results_summary.md` §8 |
| 24 | no lncRNA positive control available | manuscript §3.7, §3.8 | — | — | README, `docs/results_summary.md` §8, §9 |
| 25 | granule enrichment 5 genes, 18.1-fold, BH 4.9×10⁻⁴; 9 genes 4.5-fold Reactome | `stage8/table_05_go_cc.csv`, `table_03_go_bp.csv` | `scripts/enrichment/` | same | README, `docs/results_summary.md` §10 |
| 26 | **not independent replication** — 2 shared genes, 1 of 18 terms survives | manuscript §3.9; sensitivity grid in `stage8/` | `scripts/enrichment/` | same | README, `docs/results_summary.md` §10, `docs/interpretation_and_limitations.md` |
| 27 | background = 13,220 evaluable, not whole genome | `stage8/` | `scripts/enrichment/` | same | `docs/statistical_methods.md`, `docs/analytical_workflow.md` §10 |
| 28 | motif scan reproduced: all 90 published rows | `stage9/trackA_reproduction.tsv` (90 rows, verified) | `scripts/motif/`, `04_motif_analysis.py` | same | README, `docs/results_summary.md` §11 |
| 29 | 44 motifs significant vs shuffles, **0 vs real promoters**; 769-motif database | `stage9/motif_enrichment_results.tsv` | `scripts/motif/` | same | README, `docs/results_summary.md` §11 |
| 30 | NR1H4 0.00 TPM, PPARA 0.71 TPM, both last of 54 GTEx tissues | `stage9/tf_evidence_fetch_manifest.csv` + cache | `scripts/motif/` | same | `docs/results_summary.md` §11 |
| 31 | **motifs establish no TF or regulatory mechanism** | manuscript §3.10, §4 | — | — | README, `docs/statistical_methods.md`, `docs/interpretation_and_limitations.md` |
| 32 | literature panel: 2 of 3 identifiers resolve; 1 structurally unresolvable | manuscript §3.11 | `03_report_top_hits.py`, `scripts/meta_analysis/` | `results/revised/stage10/` | `docs/results_summary.md` §12 |
| 33 | the 15 limitations | manuscript §4.1 (verbatim) | — | — | `docs/interpretation_and_limitations.md` |
| 34 | **not preregistered**; stage designs committed before each stage ran | manuscript §2 preamble; git history; `docs/stage7_design.md` | gate reads thresholds from that file | — | `docs/research_questions.md`, `docs/study_design.md` |
| 35 | 89 claims traced; 17 committed outputs | `stage14/claim_to_evidence_audit.tsv` | `scripts/manuscript/validate_manuscript_numbers.py` | same | README, `docs/reproducibility.md`, `results/README.md` |

## Discrepancies investigated

**D-1 — transfer row count (row 11).** The brief and manuscript say 624; the file
holds **1,312** rows. Investigated: 624 is the subset
`same_cohort == false` ∧ `target_tissue == whole_blood` ∧ source also whole blood ∧
`model == unadj`, which the gate reproduces exactly (42 ordered pairs, 14.9
rows/pair). **No error.** The public documentation now states the filter explicitly
rather than implying the file has 624 rows.

**D-2 — adjusted-model gene count.** A first pass over
`stability_classification.csv.gz` filtering `model == "adj"` returned 0, which
appeared to contradict the manuscript's "eight". The model label is
`adj-PC1+PC2`. Correct filter returns **8 protein-coding + 12 outside both
tracks**, matching the manuscript exactly. **Filter error on this side, not a
discrepancy.**

**D-3 — "90 of 90" phrasing.** Present in the canonical Abstract and the public
docs, absent from the three journal variants' rewritten abstracts. Investigated:
§3.10, carried **verbatim** into all three variants, states "all 90 published
rows, with identical scores and identical positions", and
`trackA_reproduction.tsv` has exactly **90 rows**. The claim is present
everywhere; only one Abstract phrasing differs. **No inconsistency.**

**D-4 — README sample counts.** The former public README's "466 samples (244 T2D,
222 Control)" is arithmetically correct for all eight series (456 + 10; 239 + 5;
217 + 5) but describes a pooling the completed study does not perform.
**Superseded scope, not a wrong number** — recorded, and the README now states the
primary analysis precisely.

## Sources deliberately **not** treated as authoritative

| Source | Why not |
|---|---|
| the former `README.md` | described the first-pass analysis; contradicted the completed findings on motifs and candidate genes |
| `RESULTS_SUMMARY.md` | first-pass write-up; superseded by `docs/results_summary.md` |
| `data/tables/`, `data/figures/` | first-pass outputs; the reported results live under `results/revised/` |
| `docs/stage*` reports | development records. **Exception:** `docs/stage7_design.md` is authoritative for the pre-specified stability thresholds, and the gate reads it at run time |
| the three journal variants | authoritative for journal-specific framing only; their Methods/Results/Limitations are carried verbatim from the canonical manuscript |
