# Stage 6 result tables (generated)

Every value is read from a committed CSV by `scripts/meta_analysis/summarise_stage6.py`. None is hand-typed.

## T1. Analysis populations

| cohort | tissue | role | n_case | n_ctrl | n_total | methods | models | genes |
|---|---|---|---|---|---|---|---|---|
| GSE114192 | whole_blood | whole-blood primary | 52 | 36 | 88 | 4 | 2 | 14377 |
| GSE153315 | whole_blood | whole-blood primary | 20 | 10 | 30 | 4 | 2 | 18437 |
| GSE154881 | whole_blood | whole-blood primary | 5 | 5 | 10 | 4 | 1 | 12267 |
| GSE181143 | whole_blood | whole-blood primary | 55 | 75 | 130 | 4 | 2 | 10970 |
| GSE184050 | whole_blood | whole-blood primary; tissue field ambiguous | 25 | 33 | 58 | 2 | 2 | 24736 |
| GSE185011 | PBMC | PBMC sensitivity only (never pooled) | 5 | 5 | 10 | 2 | 1 | 28095 |
| GSE221521 | whole_blood | whole-blood primary | 74 | 50 | 124 | 4 | 2 | 17095 |
| GSE280402 | whole_blood | whole-blood primary | 8 | 8 | 16 | 4 | 1 | 16941 |

Whole-blood primary analysis: **7 cohorts, 456 samples** (239 T2D / 217 Control). GSE185011 (PBMC, 10 samples) is excluded from every primary result.

## T2. Gene-identifier harmonisation

| mapping_status | GSE114192 | GSE153315 | GSE154881 | GSE181143 | GSE184050 | GSE185011 | GSE221521 | GSE280402 |
|---|---|---|---|---|---|---|---|---|
| ambiguous_not_resolved | 0 | 4 | 0 | 0 | 5 | 4 | 0 | 0 |
| current_symbol | 13364 | 14317 | 11839 | 10849 | 21607 | 16348 | 14784 | 14570 |
| ensembl_symbol_collision_kept_separate | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| ensembl_to_symbol | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 |
| not_in_gencode | 3 | 3377 | 0 | 21 | 2203 | 10767 | 2080 | 63 |
| symbol_harmonised | 0 | 618 | 0 | 96 | 867 | 719 | 146 | 0 |
| unnamed_locus | 1010 | 0 | 428 | 0 | 0 | 0 | 0 | 2304 |
| unresolved_symbol | 0 | 119 | 0 | 4 | 48 | 254 | 83 | 0 |
| vintage_collision_kept_separate | 0 | 2 | 0 | 0 | 7 | 3 | 2 | 0 |

Totals across cohorts: `current_symbol` 117,678, `not_in_gencode` 18,514, `unnamed_locus` 3,742, `symbol_harmonised` 2,446, `unresolved_symbol` 508, `vintage_collision_kept_separate` 14, `ambiguous_not_resolved` 13, `ensembl_to_symbol` 3, `ensembl_symbol_collision_kept_separate` 1.

### T2b. Canonical genes by track and whole-blood coverage

| stratum | lncRNA | other | protein_coding |
|---|---|---|---|
| 1 | 3316 | 10878 | 4695 |
| 2 | 810 | 1041 | 1062 |
| 3 | 390 | 368 | 751 |
| 4 | 205 | 233 | 789 |
| 5 | 150 | 142 | 1048 |
| 6 | 145 | 116 | 2906 |
| 7 | 94 | 33 | 7726 |

- Measured in **≥ 3** whole-blood cohorts: protein_coding **13,220**, lncRNA **984**, other **892**
- Measured in **≥ 5** whole-blood cohorts: protein_coding **11,680**, lncRNA **389**, other **291**
- Measured in **≥ 7** whole-blood cohorts: protein_coding **7,726**, lncRNA **94**, other **33**

The lncRNA track has **984** genes evaluable at ≥3 cohorts but only **94** measured in all seven. 94 of those is the Stage 5 common-space figure; neither number is the lncRNA transcriptome.

### T2c. Standard errors derived from committed test statistics

Rows with no derivable SE: **19** of **673,386** (0.0028%). Excluded from inverse-variance synthesis and counted, never imputed.

| cohort | method | model | n_rows | n_without_se | pct_without_se |
|---|---|---|---|---|---|
| GSE153315 | edgeR | adj-PC1+PC2 | 18437 | 1 | 0.005 |
| GSE184050 | limma_trend | adj-PC1+PC2 | 24737 | 2 | 0.008 |
| GSE184050 | limma_trend | unadj | 24737 | 2 | 0.008 |
| GSE184050 | welch_t | unadj | 24737 | 2 | 0.008 |
| GSE185011 | limma_trend | unadj | 28095 | 2 | 0.007 |
| GSE185011 | welch_t | unadj | 28095 | 10 | 0.036 |

## T3. Meta-analysis results by track

| track | n_rows | n_genes | n_sig_fixed_effect_stratum | n_sig_stouffer_stratum | n_sig_fixed_effect_global | cohort_set | bh_method | min_cohorts |
|---|---|---|---|---|---|---|---|---|
| A_protein_coding | 86471 | 13220 | 186 | 70 | 131 | GSE221521;GSE280402;GSE154881;GSE153315;GSE184050;GSE181143;GSE114192 | Benjamini-Hochberg | 3 |
| B_lncRNA | 4785 | 984 | 14 | 18 | 2 | GSE221521;GSE280402;GSE154881;GSE153315;GSE184050;GSE181143;GSE114192 | Benjamini-Hochberg | 3 |
| C_combined | 96039 | 15096 | 213 | 92 | 150 | GSE221521;GSE280402;GSE154881;GSE153315;GSE184050;GSE181143;GSE114192 | Benjamini-Hochberg | 3 |

### T3b. Every method reported (review 4.4)

| track | method | model | n_genes | best_padj_fixed_effect | n_sig_fixed_effect | best_padj_stouffer | n_sig_stouffer | n_perfect_concordance | n_perfect_concordance_ge5_cohorts |
|---|---|---|---|---|---|---|---|---|---|
| A_protein_coding | DESeq2 | adj-PC1+PC2 | 11876 | 0.000223 | 14 | 0.0002553 | 4 | 2012 | 0 |
| A_protein_coding | DESeq2 | unadj | 12541 | 5.45e-05 | 48 | 2.017e-05 | 33 | 454 | 198 |
| A_protein_coding | edgeR | adj-PC1+PC2 | 11876 | 0.0004266 | 6 | 0.006545 | 3 | 2035 | 0 |
| A_protein_coding | edgeR | unadj | 12541 | 0.0004226 | 34 | 0.0002157 | 23 | 450 | 191 |
| A_protein_coding | limma_voom | adj-PC1+PC2 | 11876 | 0.00213 | 18 | 0.01724 | 2 | 1958 | 0 |
| A_protein_coding | limma_voom | unadj | 12541 | 3.137e-07 | 12 | 1.142e-05 | 2 | 439 | 196 |
| A_protein_coding | welch_t | unadj | 13220 | 3.541e-06 | 54 | 0.02192 | 3 | 341 | 94 |
| B_lncRNA | DESeq2 | adj-PC1+PC2 | 436 | 0.0686 | 0 | 0.01924 | 6 | 125 | 0 |
| B_lncRNA | DESeq2 | unadj | 831 | 0.04029 | 2 | 0.02278 | 6 | 110 | 9 |
| B_lncRNA | edgeR | adj-PC1+PC2 | 436 | 0.02673 | 1 | 0.02074 | 1 | 124 | 0 |
| B_lncRNA | edgeR | unadj | 831 | 0.02659 | 2 | 0.04433 | 2 | 115 | 12 |
| B_lncRNA | limma_voom | adj-PC1+PC2 | 436 | 0.04444 | 3 | 0.01523 | 3 | 107 | 0 |
| B_lncRNA | limma_voom | unadj | 831 | 0.0339 | 1 | 0.1259 | 0 | 102 | 12 |
| B_lncRNA | welch_t | unadj | 984 | 0.001335 | 5 | 0.06418 | 0 | 114 | 17 |
| C_combined | DESeq2 | adj-PC1+PC2 | 12808 | 0.0002619 | 13 | 0.0002999 | 10 | 2255 | 0 |
| C_combined | DESeq2 | unadj | 14173 | 0.0001052 | 47 | 1.946e-05 | 43 | 658 | 224 |
| C_combined | edgeR | adj-PC1+PC2 | 12808 | 0.000501 | 7 | 0.007687 | 4 | 2281 | 0 |
| C_combined | edgeR | unadj | 14173 | 0.0005799 | 39 | 0.0004161 | 28 | 652 | 214 |
| C_combined | limma_voom | adj-PC1+PC2 | 12808 | 0.002502 | 17 | 0.02025 | 2 | 2211 | 0 |
| C_combined | limma_voom | unadj | 14173 | 6.052e-07 | 21 | 2.204e-05 | 3 | 664 | 234 |
| C_combined | welch_t | unadj | 15096 | 3.859e-06 | 69 | 0.03408 | 2 | 583 | 135 |

`n_perfect_concordance_ge5_cohorts` separates genes whose perfect sign agreement rests on 5+ cohorts from those where it rests on 3 — at 3 cohorts, perfect agreement occurs by chance 25% of the time.

### T3c. Methods that could not be meta-analysed, with reasons

| method | n_whole_blood_cohorts | reason |
|---|---|---|
| limma_trend | 1 | only 1 whole-blood cohort(s) ran this method; a cross-cohort meta-analysis needs at least 3 |

## T4. Significant genes, Track B (lncRNA) — the primary track

| canonical_id | canonical_symbol | method | model | n_cohorts_contributing | coverage_stratum | fe_log2FC | fe_ci_low | fe_ci_high | fe_p | padj_fe_stratum | padj_stouffer_stratum | concordance | concordance_p_posthoc | het_I2 | re_unstable_k_lt_5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| BAIAP2-DT | BAIAP2-DT | welch_t | unadj | 7 | 7_cohorts | -0.2522 | -0.3661 | -0.1383 | 1.421e-05 | 0.001335 | 0.792 | 0.5714 | 1 | 91.85 | False |
| ENSG00000261804 | nan | welch_t | unadj | 3 | 3_cohorts | -0.8323 | -1.225 | -0.4396 | 3.266e-05 | 0.01274 | 0.211 | 1 | 0.25 | 64.53 | True |
| LIPE-AS1 | LIPE-AS1 | edgeR | unadj | 3 | 3_cohorts | -0.8399 | -1.259 | -0.4205 | 8.655e-05 | 0.02659 | 0.04433 | 0.6667 | 1 | 83.77 | True |
| SNHG19 | SNHG19 | edgeR | unadj | 3 | 3_cohorts | -0.3798 | -0.5756 | -0.1839 | 0.0001445 | 0.02659 | 0.04433 | 0.6667 | 1 | 48.97 | True |
| HCG11 | HCG11 | edgeR | adj-PC1+PC2 | 4 | 4_cohorts | 0.1371 | 0.06527 | 0.209 | 0.0001843 | 0.02673 | 0.02074 | 0.75 | 0.625 | 63.4 | True |
| GABPB1-AS1 | GABPB1-AS1 | welch_t | unadj | 6 | 6_cohorts | 0.2573 | 0.1212 | 0.3934 | 0.0002107 | 0.0297 | 0.06418 | 1 | 0.03125 | 0 | False |
| LINC00963 | LINC00963 | welch_t | unadj | 6 | 6_cohorts | -0.1755 | -0.2756 | -0.07537 | 0.000592 | 0.0297 | 0.9321 | 0.6667 | 0.6875 | 87.34 | False |
| TAPT1-AS1 | TAPT1-AS1 | welch_t | unadj | 6 | 6_cohorts | 0.2242 | 0.09589 | 0.3525 | 0.0006146 | 0.0297 | 0.06418 | 0.8333 | 0.2188 | 76.23 | False |
| GABPB1-AS1 | GABPB1-AS1 | limma_voom | unadj | 5 | 5_cohorts | 0.3164 | 0.1514 | 0.4813 | 0.0001704 | 0.0339 | 0.1259 | 1 | 0.0625 | 0 | False |
| GABPB1-AS1 | GABPB1-AS1 | DESeq2 | unadj | 5 | 5_cohorts | 0.3153 | 0.149 | 0.4817 | 0.0002024 | 0.04029 | 0.03344 | 1 | 0.0625 | 10.08 | False |
| SNHG19 | SNHG19 | DESeq2 | unadj | 3 | 3_cohorts | -0.3774 | -0.569 | -0.1858 | 0.0001133 | 0.04171 | 0.02278 | 0.6667 | 1 | 39.13 | True |
| TAPT1-AS1 | TAPT1-AS1 | limma_voom | adj-PC1+PC2 | 4 | 4_cohorts | 0.2274 | 0.09453 | 0.3603 | 0.0007962 | 0.04444 | 0.01523 | 1 | 0.125 | 84.31 | True |
| MIR3667HG | MIR3667HG | limma_voom | adj-PC1+PC2 | 4 | 4_cohorts | 0.2303 | 0.0941 | 0.3665 | 0.0009195 | 0.04444 | 0.01927 | 1 | 0.125 | 1.235 | True |
| HCG11 | HCG11 | limma_voom | adj-PC1+PC2 | 4 | 4_cohorts | 0.1247 | 0.05436 | 0.195 | 0.0005094 | 0.04444 | 0.01523 | 1 | 0.125 | 71.1 | True |
| ENSG00000268555 | nan | DESeq2 | unadj | 3 | 3_cohorts | 0.617 | 0.2816 | 0.9523 | 0.0003108 | 0.05719 | 0.02278 | 0.6667 | 1 | 70.09 | True |
| HCG11 | HCG11 | DESeq2 | adj-PC1+PC2 | 4 | 4_cohorts | 0.1266 | 0.05546 | 0.1977 | 0.0004865 | 0.0686 | 0.01924 | 0.75 | 0.625 | 71.9 | True |
| LINC00663 | LINC00663 | DESeq2 | adj-PC1+PC2 | 4 | 4_cohorts | 0.1793 | 0.06124 | 0.2974 | 0.002915 | 0.0686 | 0.04094 | 1 | 0.125 | 0 | True |
| FTX | FTX | DESeq2 | adj-PC1+PC2 | 4 | 4_cohorts | 0.2048 | 0.07303 | 0.3367 | 0.00232 | 0.0686 | 0.04094 | 1 | 0.125 | 0 | True |
| ADAMTSL4-AS1 | ADAMTSL4-AS1 | DESeq2 | adj-PC1+PC2 | 4 | 4_cohorts | 0.2207 | 0.07343 | 0.368 | 0.003312 | 0.0686 | 0.04094 | 1 | 0.125 | 0 | True |
| TAPT1-AS1 | TAPT1-AS1 | DESeq2 | adj-PC1+PC2 | 4 | 4_cohorts | 0.2202 | 0.08643 | 0.354 | 0.001255 | 0.0686 | 0.01924 | 1 | 0.125 | 85.94 | True |
| LINC02432 | LINC02432 | DESeq2 | unadj | 3 | 3_cohorts | 0.4157 | 0.1783 | 0.653 | 0.0005968 | 0.07321 | 0.04611 | 1 | 0.25 | 49.16 | True |
| ANKRD44-IT1 | ANKRD44-IT1 | DESeq2 | adj-PC1+PC2 | 4 | 4_cohorts | 0.1842 | 0.05844 | 0.31 | 0.004097 | 0.07425 | 0.04094 | 1 | 0.125 | 67.43 | True |
| ENSG00000230615 | nan | DESeq2 | unadj | 3 | 3_cohorts | 0.5558 | 0.1657 | 0.9459 | 0.005226 | 0.1923 | 0.04611 | 0.6667 | 1 | 86.6 | True |
| ENSG00000260592 | nan | DESeq2 | unadj | 3 | 3_cohorts | 0.4027 | 0.04306 | 0.7623 | 0.02819 | 0.3143 | 0.03433 | 0.6667 | 1 | 92.71 | True |

**24 rows** reach BH < 0.05 under either synthesis method, covering **17 distinct lncRNA genes** across 4 DE methods.

## T5. Criterion variants (decision-report options, all emitted)

| variant | n_genes | n_padj_lt_0.05 | n_raw_p_lt_0.001 | n_raw_p_lt_0.001_and_conc_ge_0.75 | n_3cohort_genes | n_perfect_concordance | median_abs_effect_score |
|---|---|---|---|---|---|---|---|
| V1_published_raw_ids_8cohorts | 16666 | 0 | 68 | 55 | 2379 | 880 | 0.02111 |
| V2_harmonised_ids_8cohorts | 16241 | 0 | 61 | 50 | 1803 | 710 | 0.01989 |
| V3_harmonised_wholeblood_7cohorts | 15096 | 0 | 47 | 35 | 1509 | 583 | 0.0196 |
| V4_binomial_weight_wholeblood | 15096 | 0 | 47 | 35 | 1509 | 583 | 0 |

Each variant changes exactly one thing from the one above it, so each effect is attributable. `padj_meta < 0.05` is **0 in every variant** — the headline null is unchanged by any of them, exactly as the decision report predicted.

## T6. Original candidates — disposition

| original_candidate | original_rank | original_n_studies | original_padj | canonical_id | mapping_status | V3_harmonised_wholeblood_7cohorts__present | V3_harmonised_wholeblood_7cohorts__n_studies | V3_harmonised_wholeblood_7cohorts__padj | disposition |
|---|---|---|---|---|---|---|---|---|---|
| EPHA2 | 17 | 8 | 0.3983 | EPHA2 | current_symbol | True | 4 | 0.7898 | retained, identity unchanged |
| TPCN1 | 3 | 8 | 0.3983 | TPCN1 | current_symbol | True | 7 | 0.4829 | retained, identity unchanged |
| ZBED3 | 16 | 8 | 0.3983 | ZBED3 | current_symbol | True | 7 | 0.2431 | retained, identity unchanged |
| LAS1L | 44 | 8 | 0.3983 | LAS1L | current_symbol | True | 6 | 0.4829 | retained, identity unchanged |
| TM9SF4 | 18 | 8 | 0.3983 | TM9SF4 | current_symbol | True | 7 | 0.3164 | retained, identity unchanged |
| GABPB1-AS1 | 10 | 8 | 0.3983 | GABPB1-AS1 | current_symbol | True | 6 | 0.2826 | retained, identity unchanged |
| LINC02044 | 42 | 5 | 0.3983 | LINC02044 | not_measured_in_stage2 | False |  |  | excluded: not present in the revised Stage 2 gene universe (did not survive edgeR::filterByExpr in any cohort) |
| ENSG00000261799 | 2 | 3 | 0.1262 | ENSG00000261799 | unnamed_locus | False |  |  | excluded from the whole-blood analysis: fewer than 3 whole-blood cohorts measure it once GSE185011 (PBMC) is removed |
| SIGLEC17P | 121 | 8 | 0.5628 | SIGLEC17P | current_symbol | True | 5 | 0.5542 | retained, identity unchanged |
| H2AFY | 1 | 3 | 0.1262 | MACROH2A1 | symbol_harmonised | True | 7 | 0.9373 | merged into MACROH2A1 by HGNC harmonisation; its cohort coverage and statistics change accordingly |

### T6b. Gene-set overlap, original vs revised

| status | n_genes |
|---|---|
| in original only | 24457 |
| in both | 15084 |
| in revised only | 12 |

## T7. Cross-cohort overlap and the quality-selected re-analysis

| comparison | pairs | median_jaccard | max_jaccard | n_p_lt_0_05 |
|---|---|---|---|---|
| baseline | 336 | 0.006579 | 0.05128 | 36 |
| stage5_quality_selected | 21 | 0 | 0.0137 | 0 |

### T7b. The quality-selected re-analysis, with its control

| method | n_selected_genes | observed_n_sig_stouffer | random_mean_n_sig | random_p95_n_sig | random_max_n_sig |
|---|---|---|---|---|---|
| DESeq2 | 325 | 38 | 1.505 | 4 | 8 |
| edgeR | 325 | 24 | 0.91 | 3 | 7 |
| limma_trend | 325 | 0 | 0 | 0 | 0 |
| limma_voom | 325 | 37 | 0.455 | 3 | 6 |
| welch_t | 325 | 29 | 0.31 | 2 | 3 |

A matched random gene set of the same size, run through the identical procedure, reaches BH < 0.05 for **0.3–1.5 genes on average**. The selected set reaches 24–38. So the apparent rescue is **not** a family-size artefact — it is entirely selection circularity: these genes were chosen as the top-ranked genes *of these same cohorts*. Stage 5's cross-cohort transfer is the leak-free test of the same question, and it was negative.

## T8. Pooled ComBat-seq comparison (review item 5)

| analysis | n_genes | n_padj_lt_0.05 | n_padj_lt_0.01 | median_abs_log2FC |
|---|---|---|---|---|
| pooled_cohort_covariate | 7942 | 0 | 0 | 0.05817 |
| pooled_combat_seq | 7942 | 59 | 25 | 0.06298 |
| pooled_no_correction | 7942 | 723 | 187 | 0.1511 |

Pooled cohorts: `GSE221521;GSE280402;GSE154881;GSE153315;GSE181143;GSE114192`. Excluded: `GSE184050;GSE185011` (ComBat-seq needs integer counts; the PBMC cohort is never pooled).

## T9. PBMC sensitivity (cross-tissue exploratory evidence)

| pbmc_method | whole_blood_method | n_shared_genes | pct_same_direction | n_wb_significant | pct_same_direction_among_wb_significant |
|---|---|---|---|---|---|
| limma_trend | DESeq2 | 12935 | 50.95 | 40 | 55 |
| limma_trend | edgeR | 12935 | 50.64 | 35 | 62.86 |
| limma_trend | limma_voom | 12935 | 51.75 | 19 | 52.63 |
| limma_trend | welch_t | 13665 | 50.46 | 64 | 54.69 |
| welch_t | DESeq2 | 12935 | 50.95 | 40 | 55 |
| welch_t | edgeR | 12935 | 50.64 | 35 | 62.86 |
| welch_t | limma_voom | 12935 | 51.75 | 19 | 52.63 |
| welch_t | welch_t | 13665 | 50.46 | 64 | 54.69 |

50% is the chance expectation. PBMC agreement is **not** independent whole-blood replication: PBMC is a leukocyte subset of whole blood, so a shared direction can arise from the same cells measured twice.

## T10. Tissue sensitivity: leaving out the ambiguous cohort

| track | genes_7_cohorts | sig_7_cohorts | genes_without_GSE184050 | sig_without_GSE184050 |
|---|---|---|---|---|
| A_protein_coding | 13220 | 186 | 12541 | 325 |
| B_lncRNA | 984 | 14 | 831 | 13 |
| C_combined | 15096 | 213 | 14173 | 346 |

