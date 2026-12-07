# Stage 7 result tables (generated)

Every value is read from a committed CSV by `scripts/stage7/summarise_stage7.py`. None is hand-typed.

## T1. Positive-control selection and evidence

| control_set | tier | gene | biotype | measurable_n_whole_blood | technically_suitable | expected_direction | tissue |
|---|---|---|---|---|---|---|---|
| PC-T_sex_female_high | technical (machinery) | XIST | lncRNA | 6 | yes | +1 in female vs male | all tissues incl. whole blood |
| PC-T_sex_male_high | technical (machinery) | RPS4Y1 | protein_coding | 7 | yes | -1 in female vs male (Y-linked: male-only) | all tissues incl. whole blood |
| PC-T_sex_male_high | technical (machinery) | DDX3Y | protein_coding | 7 | yes | -1 in female vs male (Y-linked: male-only) | all tissues incl. whole blood |
| PC-T_sex_male_high | technical (machinery) | KDM5D | protein_coding | 7 | yes | -1 in female vs male (Y-linked: male-only) | all tissues incl. whole blood |
| PC-T_sex_male_high | technical (machinery) | UTY | protein_coding | 7 | yes | -1 in female vs male (Y-linked: male-only) | all tissues incl. whole blood |
| PC-T_sex_male_high | technical (machinery) | EIF1AY | protein_coding | 7 | yes | -1 in female vs male (Y-linked: male-only) | all tissues incl. whole blood |
| PC-T_sex_male_high | technical (machinery) | USP9Y | protein_coding | 6 | yes | -1 in female vs male (Y-linked: male-only) | all tissues incl. whole blood |
| PC-T_sex_male_high | technical (machinery) | TXLNGY | lncRNA|transcribed_unprocessed_pseudogene | 5 | yes | -1 in female vs male (Y-linked: male-only) | all tissues incl. whole blood |
| PC-T_sex_male_high | technical (machinery) | NLGN4Y | protein_coding | 1 | no - below the 3-cohort threshold | -1 in female vs male (Y-linked: male-only) | all tissues incl. whole blood |
| PC-B_neutrophil_granule | biological T2D (whole blood) | DEFA1 | protein_coding | 2 | no - below the 3-cohort threshold | not independently established (measured, not assumed) | whole blood |
| PC-B_neutrophil_granule | biological T2D (whole blood) | DEFA1B | protein_coding | 4 | yes | not independently established (measured, not assumed) | whole blood |
| PC-B_neutrophil_granule | biological T2D (whole blood) | DEFA3 | protein_coding | 6 | yes | not independently established (measured, not assumed) | whole blood |
| PC-B_neutrophil_granule | biological T2D (whole blood) | DEFA4 | protein_coding | 5 | yes | not independently established (measured, not assumed) | whole blood |
| PC-B_neutrophil_granule | biological T2D (whole blood) | ELANE | protein_coding | 4 | yes | not independently established (measured, not assumed) | whole blood |
| PC-B_neutrophil_granule | biological T2D (whole blood) | MPO | protein_coding | 7 | yes | not independently established (measured, not assumed) | whole blood |
| PC-B_neutrophil_granule | biological T2D (whole blood) | LTF | protein_coding | 7 | yes | not independently established (measured, not assumed) | whole blood |
| PC-B_neutrophil_granule | biological T2D (whole blood) | CAMP | protein_coding | 6 | yes | not independently established (measured, not assumed) | whole blood |
| PC-B_neutrophil_granule | biological T2D (whole blood) | LCN2 | protein_coding | 7 | yes | not independently established (measured, not assumed) | whole blood |
| PC-B_neutrophil_granule | biological T2D (whole blood) | CEACAM8 | protein_coding | 7 | yes | not independently established (measured, not assumed) | whole blood |
| PC-B_neutrophil_granule | biological T2D (whole blood) | BPI | protein_coding | 7 | yes | not independently established (measured, not assumed) | whole blood |
| PC-B_neutrophil_granule | biological T2D (whole blood) | CTSG | protein_coding | 4 | yes | not independently established (measured, not assumed) | whole blood |
| PC-B_neutrophil_granule | biological T2D (whole blood) | PRTN3 | protein_coding | 3 | yes | not independently established (measured, not assumed) | whole blood |
| PC-B_neutrophil_granule | biological T2D (whole blood) | OLFM4 | protein_coding | 5 | yes | not independently established (measured, not assumed) | whole blood |
| PC-B_neutrophil_granule | biological T2D (whole blood) | MMP8 | protein_coding | 6 | yes | not independently established (measured, not assumed) | whole blood |
| PC-B_neutrophil_granule | biological T2D (whole blood) | MMP9 | protein_coding | 7 | yes | not independently established (measured, not assumed) | whole blood |
| PC-G_TXNIP | biological T2D (PBMC evidence; tissue mismatch) | TXNIP | protein_coding | 6 | yes | +1 (up in T2D) | PBMC (NOT whole blood - disclosed mismatch) |
| PC-X_erythroid | tissue control | HBB | protein_coding | 7 | yes | far higher in whole blood than in PBMC | whole blood vs PBMC |
| PC-X_erythroid | tissue control | HBA1 | protein_coding | 7 | yes | far higher in whole blood than in PBMC | whole blood vs PBMC |
| PC-X_erythroid | tissue control | HBA2 | protein_coding | 7 | yes | far higher in whole blood than in PBMC | whole blood vs PBMC |
| PC-X_erythroid | tissue control | ALAS2 | protein_coding | 7 | yes | far higher in whole blood than in PBMC | whole blood vs PBMC |
| PC-X_erythroid | tissue control | SLC4A1 | protein_coding | 7 | yes | far higher in whole blood than in PBMC | whole blood vs PBMC |

Evidence sources, one per tier:

- **PC-T_sex_female_high** — Established human biology; independent of any T2D dataset
- **PC-T_sex_male_high** — Established human biology; independent of any T2D dataset
- **PC-B_neutrophil_granule** — Gudmundsdottir et al., Genome Medicine 2020, doi:10.1186/s13073-020-00806-6, PMID 33261667; 2,916 participants (789 T2D), whole blood
- **PC-G_TXNIP** — Szpigel et al., Diabetologia 2018, doi:10.1007/s00125-017-4462-5, PMID 28988346; PBMC
- **PC-X_erythroid** — Established blood biology; validates the tissue decision itself

## T2. PC-T, the machinery control (sex contrast)

| gene | expected | k | cohorts | fe_log2FC | fe_ci_low | fe_ci_high | fe_p | het_I2 | concordance | min_cohort_padj |
|---|---|---|---|---|---|---|---|---|---|---|
| XIST | female-high | 2 | GSE153315;GSE184050 | -8.967 | -10.04 | -7.896 | 1.294e-60 | 0 | 1 | 0.0001816 |
| RPS4Y1 | male-high (Y-linked) | 3 | GSE153315;GSE181143;GSE184050 | 8.284 | 7.922 | 8.645 | 0 | 96.56 | 1 | 5.118e-10 |
| DDX3Y | male-high (Y-linked) | 3 | GSE153315;GSE181143;GSE184050 | 8.469 | 8.225 | 8.712 | 0 | 95.92 | 1 | 5.375e-15 |
| KDM5D | male-high (Y-linked) | 3 | GSE153315;GSE181143;GSE184050 | 8.441 | 8.293 | 8.59 | 0 | 93.74 | 1 | 3.344e-23 |
| UTY | male-high (Y-linked) | 3 | GSE153315;GSE181143;GSE184050 | 8.708 | 8.475 | 8.942 | 0 | 99.15 | 1 | 7.597e-30 |
| EIF1AY | male-high (Y-linked) | 3 | GSE153315;GSE181143;GSE184050 | 6.467 | 6.02 | 6.914 | 7.057e-177 | 95.52 | 1 | 9.674e-07 |
| USP9Y | male-high (Y-linked) | 3 | GSE153315;GSE181143;GSE184050 | 8.402 | 8.203 | 8.6 | 0 | 96.42 | 1 | 4.894e-21 |
| TXLNGY | male-high (Y-linked) | 2 | GSE181143;GSE184050 | 7.832 | 7.582 | 8.081 | 0 | 98.04 | 1 | 8.538e-16 |
| NLGN4Y | male-high (Y-linked) | 1 | GSE184050 | 2.165 | 1.566 | 2.765 | 1.485e-12 |  | 1 | 0.04229 |

log2FC is **male minus female**. XIST negative (female-high) and the Y-linked genes positive (male-high) are the correct directions. Concordance is 1.00 for every gene.

### T2b. Cohorts with no usable sex metadata

| cohort | n_with_sex | reason |
|---|---|---|
| GSE221521 | 0 | no sample has a sex annotation |
| GSE280402 | 0 | no sample has a sex annotation |
| GSE154881 | 0 | no sample has a sex annotation |
| GSE114192 | 0 | no sample has a sex annotation |

## T3. PC-B and PC-G, the biological T2D controls

| control_set | gene | method | k | fe_log2FC | fe_ci_low | fe_ci_high | fe_p | padj_fe_stratum | concordance | het_I2 |
|---|---|---|---|---|---|---|---|---|---|---|
| PC-B_neutrophil_granule | MMP8 | edgeR | 5 | 0.7493 | 0.4144 | 1.084 | 1.16e-05 | 0.009653 | 0.8 | 29.38 |
| PC-B_neutrophil_granule | LTF | edgeR | 6 | 0.6479 | 0.3302 | 0.9657 | 6.427e-05 | 0.1021 | 0.8333 | 0 |
| PC-B_neutrophil_granule | CAMP | DESeq2 | 5 | 0.4327 | 0.2037 | 0.6617 | 0.0002125 | 0.03754 | 0.8 | 70.53 |
| PC-B_neutrophil_granule | BPI | edgeR | 6 | 0.4569 | 0.2005 | 0.7133 | 0.0004781 | 0.131 | 0.6667 | 80.71 |
| PC-B_neutrophil_granule | OLFM4 | DESeq2 | 4 | 0.6195 | 0.2638 | 0.9751 | 0.0006401 | 0.0675 | 1 | 0 |
| PC-B_neutrophil_granule | ELANE | edgeR | 3 | 0.7126 | 0.2903 | 1.135 | 0.0009411 | 0.06269 | 0.6667 | 86.12 |
| PC-B_neutrophil_granule | DEFA4 | DESeq2 | 4 | 0.5314 | 0.1702 | 0.8926 | 0.003937 | 0.1556 | 1 | 21.76 |
| PC-B_neutrophil_granule | LCN2 | DESeq2 | 6 | 0.3213 | 0.1022 | 0.5404 | 0.004048 | 0.1985 | 0.8333 | 62.98 |
| PC-B_neutrophil_granule | CEACAM8 | edgeR | 6 | 0.3551 | 0.09893 | 0.6113 | 0.00659 | 0.2469 | 0.8333 | 0 |
| PC-B_neutrophil_granule | MMP9 | edgeR | 6 | 0.3114 | 0.06981 | 0.553 | 0.01153 | 0.3082 | 0.8333 | 73.04 |
| PC-B_neutrophil_granule | CTSG | DESeq2 | 3 | 0.5269 | 0.103 | 0.9508 | 0.01484 | 0.2144 | 1 | 0 |
| PC-B_neutrophil_granule | MPO | DESeq2 | 6 | 0.2668 | 0.05034 | 0.4832 | 0.0157 | 0.3078 | 0.8333 | 22.3 |
| PC-B_neutrophil_granule | PRTN3 | welch_t | 3 | 0.4126 | 0.01001 | 0.8151 | 0.04457 | 0.5274 | 0.6667 | 0 |
| PC-B_neutrophil_granule | DEFA1B | DESeq2 | 4 | 0.464 | -0.005307 | 0.9334 | 0.05264 | 0.4812 | 0.75 | 0 |
| PC-B_neutrophil_granule | DEFA3 | DESeq2 | 6 | 0.2993 | -0.04658 | 0.6452 | 0.08988 | 0.539 | 0.6667 | 0 |
| PC-G_TXNIP | TXNIP | welch_t | 6 | -0.08799 | -0.1742 | -0.001774 | 0.04547 | 0.4047 | 0.6667 | 81.91 |

Not evaluable: `DEFA1` (not evaluable: fewer than 3 whole-blood cohorts measure it)

### T3b. PC-B set-level coordinated shift

| method | n_genes | n_pos | n_neg | set_concordance | dominant_direction | set_p_posthoc | background_frac_positive | set_size | random_sets_with_perfect_agreement | empirical_p_vs_random_sets |
|---|---|---|---|---|---|---|---|---|---|---|
| DESeq2 | 14 | 14 | 0 | 1 | up in T2D | 0.0001221 | 0.5101 | 14 | 0 | 0.0004998 |
| edgeR | 14 | 14 | 0 | 1 | up in T2D | 0.0001221 | 0.4986 | 14 | 0 | 0.0004998 |
| limma_voom | 14 | 13 | 1 | 0.9286 | up in T2D | 0.001831 | 0.5132 | 14 | 0 | 0.0004998 |
| welch_t | 15 | 15 | 0 | 1 | up in T2D | 6.104e-05 | 0.4871 | 15 | 0 | 0.0004998 |

The naive binomial p assumes independence, which co-expressed granule genes violate. The random-set control is the honest comparison, and it is itself optimistic because random sets are less correlated than a real module. **The coordinated shift is the finding, not the exact p-value.**

## T4. Simulation parameters, measured from the real data

| cohort | n_case | n_ctrl | n_total | n_genes_tested | se_median | se_q10 | se_q90 | observed_log2FC_sd |
|---|---|---|---|---|---|---|---|---|
| GSE181143 | 55 | 75 | 130 | 10970 | 0.1777 | 0.07797 | 0.3814 | 0.2799 |
| GSE221521 | 74 | 50 | 124 | 17095 | 0.1466 | 0.06873 | 0.2255 | 0.2012 |
| GSE114192 | 52 | 36 | 88 | 14377 | 0.1153 | 0.06254 | 0.2296 | 0.2588 |
| GSE184050 | 25 | 33 | 58 | 24736 | 0.1485 | 0.06556 | 0.2785 | 0.1637 |
| GSE153315 | 20 | 10 | 30 | 18437 | 0.7091 | 0.4003 | 1.018 | 0.8814 |
| GSE280402 | 8 | 8 | 16 | 16941 | 0.273 | 0.1297 | 0.6773 | 0.4012 |
| GSE154881 | 5 | 5 | 10 | 12267 | 0.5535 | 0.2822 | 0.9335 | 1.311 |

### T4b. Coverage distribution preserved by the simulator

| n_cohorts | ALL | lncRNA | other | protein_coding |
|---|---|---|---|---|
| 3 | 1509 | 390 | 368 | 751 |
| 4 | 1227 | 205 | 233 | 789 |
| 5 | 1340 | 150 | 142 | 1048 |
| 6 | 3167 | 145 | 116 | 2906 |
| 7 | 7853 | 94 | 33 | 7726 |

lncRNAs are concentrated at low coverage (39.6% at 3 cohorts) while protein-coding genes are concentrated at high coverage (58.4% at 7). The simulator reproduces this imbalance by construction.

## T5. Criterion performance by scenario

### A_complete_null  (δ = 0.000 log2FC, 1000 replicates)

| criterion | fpr | fwer | fdr | sensitivity | sensitivity_lo | sensitivity_hi | specificity | ppv | npv | auc | bias |
|---|---|---|---|---|---|---|---|---|---|---|---|
| FE_global | 3.65e-05 | 0.064 | 0.064 |  |  |  | 1 | 0 | 1 |  |  |
| FE_stratum | 0.000133 | 0.216 | 0.216 |  |  |  | 0.9999 | 0 | 1 |  |  |
| V1_V2_stouffer_global | 2.65e-05 | 0.051 | 0.051 |  |  |  | 1 | 0 | 1 |  |  |
| V3_stouffer_stratum | 0.0001335 | 0.219 | 0.219 |  |  |  | 0.9999 | 0 | 1 |  |  |
| V4_stouffer_stratum_conc | 2.55e-05 | 0.049 | 0.049 |  |  |  | 1 | 0 | 1 |  |  |

### B_shared_effect  (δ = 0.444 log2FC, 1000 replicates)

| criterion | fpr | fwer | fdr | sensitivity | sensitivity_lo | sensitivity_hi | specificity | ppv | npv | auc | bias |
|---|---|---|---|---|---|---|---|---|---|---|---|
| FE_global | 0.00509 | 1 | 0.04478 | 0.9761 | 0.9535 | 0.9951 | 0.9949 | 0.9552 | 0.9973 | 0.9976 | -0.0002336 |
| FE_stratum | 0.005183 | 1 | 0.04558 | 0.9756 | 0.9524 | 0.995 | 0.9948 | 0.9544 | 0.9973 | 0.9976 | -0.0002336 |
| V1_V2_stouffer_global | 0.00497 | 1 | 0.04418 | 0.966 | 0.9381 | 0.9895 | 0.995 | 0.9558 | 0.9962 | 0.9967 | -0.0002336 |
| V3_stouffer_stratum | 0.005107 | 1 | 0.04537 | 0.9655 | 0.9375 | 0.9898 | 0.9949 | 0.9546 | 0.9962 | 0.9967 | -0.0002336 |
| V4_stouffer_stratum_conc | 0.001168 | 0.872 | 0.02574 | 0.3973 | 0.3316 | 0.4659 | 0.9988 | 0.9743 | 0.9373 | 0.9967 | -0.0002336 |

### C_partial_replication  (δ = 0.444 log2FC, 1000 replicates)

| criterion | fpr | fwer | fdr | sensitivity | sensitivity_lo | sensitivity_hi | specificity | ppv | npv | auc | bias |
|---|---|---|---|---|---|---|---|---|---|---|---|
| FE_global | 0.002591 | 0.991 | 0.04474 | 0.4914 | 0.412 | 0.57 | 0.9974 | 0.9553 | 0.9464 | 0.8621 | -0.2492 |
| FE_stratum | 0.002708 | 0.991 | 0.04653 | 0.4931 | 0.4171 | 0.5686 | 0.9973 | 0.9535 | 0.9466 | 0.8621 | -0.2492 |
| V1_V2_stouffer_global | 0.002411 | 0.979 | 0.0447 | 0.4562 | 0.3762 | 0.5395 | 0.9976 | 0.9553 | 0.9429 | 0.8824 | -0.2492 |
| V3_stouffer_stratum | 0.002527 | 0.99 | 0.04652 | 0.4588 | 0.3809 | 0.54 | 0.9975 | 0.9535 | 0.9432 | 0.8824 | -0.2492 |
| V4_stouffer_stratum_conc | 0.0007033 | 0.703 | 0.1409 | 0.03785 | 0.01237 | 0.06701 | 0.9993 | 0.8591 | 0.9034 | 0.8824 | -0.2492 |

### D_opposing_effects  (δ = 0.444 log2FC, 1000 replicates)

| criterion | fpr | fwer | fdr | sensitivity | sensitivity_lo | sensitivity_hi | specificity | ppv | npv | auc | bias |
|---|---|---|---|---|---|---|---|---|---|---|---|
| FE_global | 0.003382 | 0.996 | 0.04574 | 0.6321 | 0.5591 | 0.7056 | 0.9966 | 0.9543 | 0.9608 | 0.9007 | -0.4424 |
| FE_stratum | 0.00348 | 0.996 | 0.04698 | 0.6328 | 0.5596 | 0.7033 | 0.9965 | 0.953 | 0.9608 | 0.9007 | -0.4424 |
| V1_V2_stouffer_global | 0.002424 | 0.981 | 0.04491 | 0.4593 | 0.3769 | 0.5446 | 0.9976 | 0.9551 | 0.9434 | 0.8476 | -0.4424 |
| V3_stouffer_stratum | 0.002547 | 0.985 | 0.04701 | 0.4603 | 0.3777 | 0.5445 | 0.9975 | 0.953 | 0.9435 | 0.8476 | -0.4424 |
| V4_stouffer_stratum_conc | 0.0006382 | 0.666 | 0.2616 | 0.01528 | 0 | 0.03244 | 0.9994 | 0.7341 | 0.9016 | 0.8476 | -0.4424 |

### E_small_effects  (δ = 0.263 log2FC, 1000 replicates)

| criterion | fpr | fwer | fdr | sensitivity | sensitivity_lo | sensitivity_hi | specificity | ppv | npv | auc | bias |
|---|---|---|---|---|---|---|---|---|---|---|---|
| FE_global | 0.004454 | 1 | 0.04553 | 0.8367 | 0.7751 | 0.8878 | 0.9955 | 0.9545 | 0.9822 | 0.9824 | -0.0003254 |
| FE_stratum | 0.004547 | 1 | 0.04653 | 0.835 | 0.7766 | 0.886 | 0.9955 | 0.9535 | 0.982 | 0.9824 | -0.0003254 |
| V1_V2_stouffer_global | 0.00407 | 1 | 0.04549 | 0.7649 | 0.6976 | 0.8248 | 0.9959 | 0.9545 | 0.9745 | 0.975 | -0.0003254 |
| V3_stouffer_stratum | 0.004196 | 1 | 0.04693 | 0.7635 | 0.6935 | 0.8238 | 0.9958 | 0.9531 | 0.9744 | 0.975 | -0.0003254 |
| V4_stouffer_stratum_conc | 0.001029 | 0.828 | 0.04 | 0.2211 | 0.1658 | 0.285 | 0.999 | 0.96 | 0.9204 | 0.975 | -0.0003254 |

### F_moderate_large  (δ = 0.678 log2FC, 1000 replicates)

| criterion | fpr | fwer | fdr | sensitivity | sensitivity_lo | sensitivity_hi | specificity | ppv | npv | auc | bias |
|---|---|---|---|---|---|---|---|---|---|---|---|
| FE_global | 0.00517 | 1 | 0.04433 | 0.9957 | 0.9847 | 1 | 0.9948 | 0.9557 | 0.9995 | 0.9997 | -0.000152 |
| FE_stratum | 0.005242 | 1 | 0.04491 | 0.9957 | 0.9845 | 1 | 0.9948 | 0.9551 | 0.9995 | 0.9997 | -0.000152 |
| V1_V2_stouffer_global | 0.005197 | 1 | 0.0446 | 0.9941 | 0.981 | 1 | 0.9948 | 0.9554 | 0.9993 | 0.9995 | -0.000152 |
| V3_stouffer_stratum | 0.005279 | 1 | 0.04529 | 0.994 | 0.9812 | 1 | 0.9947 | 0.9547 | 0.9993 | 0.9995 | -0.000152 |
| V4_stouffer_stratum_conc | 0.001197 | 0.883 | 0.01945 | 0.5394 | 0.4755 | 0.6011 | 0.9988 | 0.9805 | 0.9511 | 0.9995 | -0.000152 |

### G_unequal_coverage  (δ = 0.444 log2FC, 1000 replicates)

| criterion | fpr | fwer | fdr | sensitivity | sensitivity_lo | sensitivity_hi | specificity | ppv | npv | auc | bias |
|---|---|---|---|---|---|---|---|---|---|---|---|
| FE_global | 0.005107 | 1 | 0.04477 | 0.9756 | 0.9502 | 0.9948 | 0.9949 | 0.9552 | 0.9973 | 0.9975 | -0.0001883 |
| FE_stratum | 0.005212 | 1 | 0.04562 | 0.9752 | 0.9513 | 0.9947 | 0.9948 | 0.9544 | 0.9972 | 0.9975 | -0.0001883 |
| V1_V2_stouffer_global | 0.00504 | 0.999 | 0.04459 | 0.9661 | 0.9378 | 0.9887 | 0.995 | 0.9554 | 0.9962 | 0.9966 | -0.0001883 |
| V3_stouffer_stratum | 0.005132 | 1 | 0.04542 | 0.9655 | 0.9368 | 0.9865 | 0.9949 | 0.9546 | 0.9962 | 0.9966 | -0.0001883 |
| V4_stouffer_stratum_conc | 0.00118 | 0.881 | 0.02599 | 0.3968 | 0.3315 | 0.4623 | 0.9988 | 0.974 | 0.9371 | 0.9966 | -0.0001883 |

### J_cohort_confounding  (δ = 0.444 log2FC, 1000 replicates)

| criterion | fpr | fwer | fdr | sensitivity | sensitivity_lo | sensitivity_hi | specificity | ppv | npv | auc | bias |
|---|---|---|---|---|---|---|---|---|---|---|---|
| FE_global | 0.2051 | 1 | 0.5791 | 0.9727 | 0.9179 | 1 | 0.7949 | 0.4209 | 0.9958 | 0.9717 | 0.0004179 |
| FE_stratum | 0.2054 | 1 | 0.5798 | 0.9719 | 0.9153 | 1 | 0.7946 | 0.4202 | 0.9957 | 0.9717 | 0.0004179 |
| V1_V2_stouffer_global | 0.1203 | 1 | 0.4137 | 0.9614 | 0.9038 | 0.9951 | 0.8797 | 0.5863 | 0.9948 | 0.9794 | 0.0004179 |
| V3_stouffer_stratum | 0.121 | 1 | 0.4157 | 0.9611 | 0.8995 | 0.995 | 0.879 | 0.5843 | 0.9947 | 0.9794 | 0.0004179 |
| V4_stouffer_stratum_conc | 0.008193 | 0.98 | 0.142 | 0.3576 | 0.2099 | 0.4952 | 0.9918 | 0.858 | 0.933 | 0.9794 | 0.0004179 |

### T5b. Performance by coverage and biotype (shared-effect scenario)

| criterion | sens_k3 | sens_k7 | fpr_k3 | fpr_k7 | sens_pc | sens_lnc | fpr_pc | fpr_lnc |
|---|---|---|---|---|---|---|---|---|
| FE_global | 0.83 | 0.9976 | 0.005131 | 0.005112 | 0.9807 | 0.9131 | 0.005089 | 0.005146 |
| FE_stratum | 0.8211 | 0.9976 | 0.004698 | 0.005237 | 0.9805 | 0.9103 | 0.005202 | 0.004975 |
| V1_V2_stouffer_global | 0.7906 | 0.9946 | 0.005102 | 0.004901 | 0.9719 | 0.8872 | 0.004956 | 0.005159 |
| V3_stouffer_stratum | 0.7795 | 0.9947 | 0.004669 | 0.005064 | 0.9716 | 0.8841 | 0.005112 | 0.00504 |
| V4_stouffer_stratum_conc | 0 | 0.5053 | 0 | 0.001322 | 0.4174 | 0.128 | 0.001217 | 0.0005024 |

## T6. Identifier fragmentation (scenario H) and selection bias (I)

| view | criterion | n_genes_retained | sensitivity | fpr | fdr |
|---|---|---|---|---|---|
| fragmented: vintage A | FE_global | 1281 | 0.8966 | 0.004611 | 0.04397 |
| fragmented: vintage A | FE_stratum | 1281 | 0.8957 | 0.004764 | 0.04545 |
| fragmented: vintage A | V1_V2_stouffer_global | 1281 | 0.8666 | 0.004551 | 0.04483 |
| fragmented: vintage A | V3_stouffer_stratum | 1281 | 0.8657 | 0.004689 | 0.04619 |
| fragmented: vintage A | V4_stouffer_stratum_conc | 1281 | 0.03228 | 0.0001265 | 0.03113 |
| fragmented: vintage B | FE_global | 1282 | 0.8977 | 0.004731 | 0.04482 |
| fragmented: vintage B | FE_stratum | 1282 | 0.8965 | 0.004854 | 0.04599 |
| fragmented: vintage B | V1_V2_stouffer_global | 1282 | 0.8675 | 0.004428 | 0.04351 |
| fragmented: vintage B | V3_stouffer_stratum | 1282 | 0.8663 | 0.004569 | 0.04488 |
| fragmented: vintage B | V4_stouffer_stratum_conc | 1282 | 0.03252 | 0.0001327 | 0.03025 |
| harmonised (one gene) | FE_global | 2000 | 0.9764 | 0.0052 | 0.04544 |
| harmonised (one gene) | FE_stratum | 2000 | 0.976 | 0.005324 | 0.04649 |
| harmonised (one gene) | V1_V2_stouffer_global | 2000 | 0.9669 | 0.005103 | 0.0451 |
| harmonised (one gene) | V3_stouffer_stratum | 2000 | 0.9662 | 0.005187 | 0.04583 |
| harmonised (one gene) | V4_stouffer_stratum_conc | 2000 | 0.3982 | 0.001218 | 0.02663 |

Splitting one true gene across two symbol vintages costs both coverage and sensitivity; harmonising restores them. It does **not** create false replication — the fragmented views have no higher false-positive rate.

| top_n | criterion | pct_called_significant | mean_concordance_p |
|---|---|---|---|
| 50 | FE_global | 59.58 | 0.3037 |
| 50 | FE_stratum | 61 | 0.3037 |
| 50 | V1_V2_stouffer_global | 100 | 0.3037 |
| 50 | V3_stouffer_stratum | 100 | 0.3037 |
| 50 | V4_stouffer_stratum_conc | 16.18 | 0.3037 |
| 100 | FE_global | 15.44 | 0.3431 |
| 100 | FE_stratum | 23.85 | 0.3431 |
| 100 | V1_V2_stouffer_global | 73.93 | 0.3431 |
| 100 | V3_stouffer_stratum | 82.25 | 0.3431 |
| 100 | V4_stouffer_stratum_conc | 10.97 | 0.3431 |
| 200 | FE_global | 0.971 | 0.396 |
| 200 | FE_stratum | 3.563 | 0.396 |
| 200 | V1_V2_stouffer_global | 0.8755 | 0.396 |
| 200 | V3_stouffer_stratum | 4.266 | 0.396 |
| 200 | V4_stouffer_stratum_conc | 0.6395 | 0.396 |
| 500 | FE_global | 0.064 | 0.4919 |
| 500 | FE_stratum | 0.3144 | 0.4919 |
| 500 | V1_V2_stouffer_global | 0.06 | 0.4919 |
| 500 | V3_stouffer_stratum | 0.2978 | 0.4919 |
| 500 | V4_stouffer_stratum_conc | 0.0532 | 0.4919 |

**The truth here is the complete null: every call is a false positive.** Selecting the strongest genes and then evaluating replication on the same data is what inflates apparent consistency.

## T7. Leave-one-cohort-out

### T7a. The vectorised synthesis reproduces committed Stage 6

| method | model | n_genes | max_abs_diff_log2FC | max_rel_diff_log2FC | max_abs_diff_p | max_abs_diff_I2 | stored_precision |
|---|---|---|---|---|---|---|---|
| DESeq2 | adj-PC1+PC2 | 12808 | 8.634e-07 | 4.936e-06 | 4.997e-07 | 5e-05 | 6 significant figures |
| DESeq2 | unadj | 14173 | 6.325e-07 | 4.933e-06 | 5e-07 | 4.999e-05 | 6 significant figures |
| edgeR | adj-PC1+PC2 | 12808 | 4.573e-06 | 4.918e-06 | 5e-07 | 5e-05 | 6 significant figures |
| edgeR | unadj | 14173 | 4.62e-06 | 4.924e-06 | 5e-07 | 5e-05 | 6 significant figures |
| limma_voom | adj-PC1+PC2 | 12808 | 4.987e-06 | 4.948e-06 | 5e-07 | 4.999e-05 | 6 significant figures |
| limma_voom | unadj | 14173 | 2.193e-06 | 4.986e-06 | 4.999e-07 | 4.998e-05 | 6 significant figures |
| welch_t | unadj | 15096 | 4.995e-07 | 4.904e-06 | 5e-07 | 5e-05 | 6 significant figures |

Stage 6's tables are stored at 6 significant figures, so the residual differences are storage rounding, not disagreement.

### T7b. Effect of removing each cohort (unadjusted model)

| dropped_cohort | method | n_sig_full | n_sig_loo | n_lost | n_gained | jaccard_candidates | spearman_rank_p | pct_sign_change | median_I2_change |
|---|---|---|---|---|---|---|---|---|---|
| GSE221521 | DESeq2 | 60 | 726 | 10 | 676 | 0.06793 | 0.4798 | 21.36 | 0 |
| GSE221521 | edgeR | 40 | 621 | 8 | 589 | 0.05087 | 0.4757 | 21.75 | 0 |
| GSE221521 | limma_voom | 28 | 448 | 7 | 427 | 0.04615 | 0.528 | 19.99 | 0.1487 |
| GSE221521 | welch_t | 61 | 580 | 2 | 521 | 0.1014 | 0.6752 | 14.58 | 0.7455 |
| GSE280402 | DESeq2 | 48 | 52 | 19 | 23 | 0.4085 | 0.9166 | 6.53 | 3.95 |
| GSE280402 | edgeR | 35 | 53 | 9 | 27 | 0.4194 | 0.8991 | 6.877 | 3.785 |
| GSE280402 | limma_voom | 30 | 44 | 7 | 21 | 0.451 | 0.8887 | 7.662 | 4.047 |
| GSE280402 | welch_t | 68 | 103 | 6 | 41 | 0.5688 | 0.9131 | 5.95 | 3.206 |
| GSE154881 | DESeq2 | 61 | 54 | 21 | 14 | 0.5333 | 0.9213 | 5.881 | 0 |
| GSE154881 | edgeR | 46 | 47 | 13 | 14 | 0.55 | 0.9128 | 6.012 | 0 |
| GSE154881 | limma_voom | 29 | 7 | 22 | 0 | 0.2414 | 0.9089 | 6.456 | 0 |
| GSE154881 | welch_t | 62 | 39 | 29 | 6 | 0.4853 | 0.9109 | 5.864 | 0 |
| GSE153315 | DESeq2 | 45 | 49 | 4 | 8 | 0.7736 | 0.9617 | 3.965 | 2.611 |
| GSE153315 | edgeR | 29 | 23 | 11 | 5 | 0.5294 | 0.9684 | 3.542 | 2.746 |
| GSE153315 | limma_voom | 25 | 20 | 11 | 6 | 0.4516 | 0.9697 | 3.55 | 2.943 |
| GSE153315 | welch_t | 61 | 67 | 7 | 13 | 0.7297 | 0.9728 | 2.939 | 2.154 |
| GSE184050 | DESeq2 | 64 | 64 | 0 | 0 | 1 | 1 | 0 | 0 |
| GSE184050 | edgeR | 50 | 50 | 0 | 0 | 1 | 1 | 0 | 0 |
| GSE184050 | limma_voom | 32 | 32 | 0 | 0 | 1 | 1 | 0 | 0 |
| GSE184050 | welch_t | 69 | 210 | 19 | 160 | 0.2183 | 0.6474 | 15.88 | 2.259 |
| GSE181143 | DESeq2 | 54 | 54 | 23 | 23 | 0.4026 | 0.7633 | 11.25 | 0 |
| GSE181143 | edgeR | 43 | 45 | 12 | 14 | 0.5439 | 0.7851 | 10.52 | 0 |
| GSE181143 | limma_voom | 30 | 28 | 17 | 15 | 0.2889 | 0.776 | 10.7 | 0 |
| GSE181143 | welch_t | 69 | 137 | 5 | 73 | 0.4507 | 0.8385 | 7.736 | 0 |
| GSE114192 | DESeq2 | 56 | 50 | 36 | 30 | 0.2326 | 0.2227 | 31.1 | 0 |
| GSE114192 | edgeR | 41 | 58 | 19 | 36 | 0.2857 | 0.2162 | 31.05 | 0 |
| GSE114192 | limma_voom | 29 | 31 | 11 | 13 | 0.4286 | 0.2358 | 30.74 | 0 |
| GSE114192 | welch_t | 66 | 26 | 52 | 12 | 0.1795 | 0.3236 | 26.11 | 0 |

### T7c. Stability classes

| track | cohort-dependent | inconclusive | moderately stable |
|---|---|---|---|
| lncRNA | 5 | 3471 | 1 |
| other | 25 | 3257 | 13 |
| protein_coding | 31 | 50730 | 82 |

**Genes reaching 'highly stable': 0.** The class requires significance in the full analysis and in all seven leave-one-out analyses, no sign change, and a pooled effect within ±25% throughout.

## T8. Candidate-level stability

| canonical_id | track | method | k_full | fe_log2FC_full | padj_full | n_loo_analyses | n_loo_significant | max_abs_rel_effect_change | most_influential_cohort | stability_class |
|---|---|---|---|---|---|---|---|---|---|---|
| BAIAP2-DT | lncRNA | welch_t | 7 | -0.2522 | 0.001335 | 7 | 6 | 0.3828 | GSE154881 | moderately stable |
| SMDT1 | protein_coding | welch_t | 4 | 0.3492 | 0.006214 | 7 | 6 | 0.4263 | GSE114192 | moderately stable |
| CRISP3 | protein_coding | DESeq2 | 5 | 0.7008 | 0.003652 | 7 | 6 | 0.1054 | GSE114192 | moderately stable |
| GIMAP7 | protein_coding | limma_voom | 6 | 0.3318 | 0.01352 | 7 | 6 | 0.07302 | GSE114192 | moderately stable |
| DIAPH1 | protein_coding | DESeq2 | 5 | -0.2066 | 0.003652 | 7 | 6 | 0.2424 | GSE114192 | moderately stable |
| MCTS1 | protein_coding | DESeq2 | 5 | 0.3076 | 0.0006823 | 7 | 6 | 0.753 | GSE114192 | moderately stable |
| RTL10 | protein_coding | welch_t | 6 | -0.1485 | 0.02309 | 7 | 6 | 0.6068 | GSE114192 | moderately stable |
| HBD | protein_coding | DESeq2 | 4 | 0.9807 | 0.0008017 | 7 | 6 | 0.3646 | GSE114192 | moderately stable |
| ADGRG1 | protein_coding | limma_voom | 4 | -0.3969 | 0.007376 | 7 | 5 | 0.6309 | GSE221521 | moderately stable |
| CD248 | protein_coding | welch_t | 6 | -0.5191 | 0.006437 | 7 | 5 | 0.2631 | GSE184050 | moderately stable |
| LGALS9C | protein_coding | limma_voom | 3 | -1.555 | 3.137e-07 | 4 | 4 | 0 | GSE221521 | inconclusive |
| ANKRD18A | protein_coding | DESeq2 | 3 | 0.7304 | 5.45e-05 | 4 | 4 | 0 | GSE221521 | inconclusive |
| H1-5 | protein_coding | limma_voom | 3 | -0.4946 | 0.004626 | 4 | 4 | 0 | GSE221521 | inconclusive |
| ZBED3 | protein_coding | welch_t | 7 | -0.2449 | 0.05011 | 7 | 3 | 0.3759 | GSE221521 | inconclusive |
| SNHG19 | lncRNA | edgeR | 3 | -0.3798 | 0.02659 | 4 | 3 | 0 | GSE280402 | inconclusive |
| GABPB1-AS1 | lncRNA | welch_t | 6 | 0.2573 | 0.0297 | 7 | 2 | 0.1406 | GSE184050 | cohort-dependent |
| TXNIP | protein_coding | welch_t | 6 | -0.08799 | 0.4081 | 7 | 1 | 0.9268 | GSE221521 | inconclusive |

`n_loo_analyses` below 7 means the gene became unevaluable when a contributing cohort was removed — its cohort-dependence **cannot be assessed**, which is why such genes are inconclusive rather than stable.

## T9. GSE184050 sensitivity

| method | model | n_sig_full | n_sig_loo | n_lost | n_gained | jaccard_candidates | spearman_rank_p | median_I2_change |
|---|---|---|---|---|---|---|---|---|
| DESeq2 | adj-PC1+PC2 | 32 | 32 | 0 | 0 | 1 | 1 | 0 |
| DESeq2 | unadj | 64 | 64 | 0 | 0 | 1 | 1 | 0 |
| edgeR | adj-PC1+PC2 | 23 | 23 | 0 | 0 | 1 | 1 | 0 |
| edgeR | unadj | 50 | 50 | 0 | 0 | 1 | 1 | 0 |
| limma_voom | adj-PC1+PC2 | 32 | 32 | 0 | 0 | 1 | 1 | 0 |
| limma_voom | unadj | 32 | 32 | 0 | 0 | 1 | 1 | 0 |
| welch_t | unadj | 69 | 210 | 19 | 160 | 0.2183 | 0.6474 | 2.259 |

Candidates for which GSE184050 is the single most influential cohort:

| canonical_id | track | k_full | fe_log2FC_full | n_loo_significant | stability_class |
|---|---|---|---|---|---|
| ADGRG1 | protein_coding | 5 | -0.2652 | 1 | inconclusive |
| CD248 | protein_coding | 6 | -0.5191 | 5 | moderately stable |
| CRISP3 | protein_coding | 6 | 0.4573 | 1 | inconclusive |
| GABPB1-AS1 | lncRNA | 6 | 0.2573 | 2 | cohort-dependent |
| H1-5 | protein_coding | 4 | -0.1754 | 1 | inconclusive |
| LGALS9C | protein_coding | 4 | -0.7616 | 4 | cohort-dependent |

