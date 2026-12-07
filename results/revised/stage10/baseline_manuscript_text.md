# Baseline manuscript, extracted verbatim

Source: `Manuscript-FINAL (2).docx` (Stage 0 identifies this as the source of truth; `Manuscript.docx` is a superseded draft).
Paragraphs: 235. This file is read-only reference for the Stage 10 claim audit; the DOCX itself is never modified.


## [0] ((front matter))

A Genome-Wide Long Non-Coding RNA Extension of a Cross-Study Meta-Analysis of Type 2 Diabetes Whole Blood Transcriptomes: Null Results, Exploratory Candidates, and a Partial Biomarker Panel Replication Check

## [1] ((front matter))

Usama Manzoor1, Ayesha Khalid2, Yulia A. Medvedeva3

## [2] ((front matter))

1Jinnah Sindh Medical University, 2Lahore College for Women University, 3Muhammad Bin Zaid University of Artificial Intelligence.

## [3] ((front matter))

Code and data: https://github.com/usamamanzoor1121-pixel/t2d-blood-lncrna

## [4] (Abstract)

Abstract

## [5] (Abstract)

Background: Whole-blood transcriptomics has been viewed as a less invasive option for examining the systemic biology of Type 2 diabetes mellitus (T2DM). However, there are many small-scale studies and little replication of the results among different populations. This heterogeneity has been further confirmed by an 8-cohort meta-analysis (Tkachenko et al., 2025) which reported "very little overlap between DEGs identified in each of the studies" and only analyzed protein-coding genes. At present, there has been no assessment of the role of long non-coding RNAs (lncRNAs) in immune and metabolic control on such a large scale as that of T2DM blood.

## [6] (Abstract)

Methods: The exact same group of public whole blood T2DM cohorts were used in the analysis as previously mentioned; i.e., eight independent GEO series from four or more countries, containing a total of 466 samples (after removing tuberculosis comorbidity confounding factors, disease complication subgroups and longitudinal duplicates). A very conservative replication focused meta-analysis was performed on each cohort using a Welch's t-test which was then combined through Stouffer's inverse-normal method (weighted by the square root of n) with a discount for concordance among the individual studies in terms of effect size. There was no cross-platform pooling of batch-incompatible studies. Genes were assigned based on full GENCODE v44 biotype (18,866 lncRNA biotype genes on the entire genome) rather than using a heuristic name filtering process. Promoters for the best candidate genes were evaluated using the complete set of 769 human transcription factor binding sites from HOCOMOCO v11. In addition, we also performed a partial replication analysis on a newly described 3-lncRNA blood biomarker panel (Wang et al., 2026).

## [7] (Abstract)

Results: In terms of both protein-coding genes and long non-coding RNA (lncRNA) genes, there were no genes that achieved FDR significance at the whole genome level (0 out of 39,541 genes tested across at least three studies, padj < 0.05; lowest padj was 0.13). The distribution of the p-values was in line with calibration (genomic inflation factor, λ = 1.08), which suggests that the lack of signals across studies is due to no real signals existing across studies and not because of a statistical artifact. A group of exploratory candidate genes EPHA2, TPCN1, ZBED3 and the lncRNAs GABPB1-AS1, SIGLEC17P and LINC02044, demonstrated significant association (p<0.001) in each cohort where they were assessed, and displayed directional consistency (75-100%) across those same cohorts. Promoter motif analysis identified NR1H4 (FXR) motifs on each side of the locus for TPCN1 and SIGLEC17P as well as PPARA and VDR motifs on each side of the TPCN1 locus, a biologically logical, hypothesis-generating patternAll three Wang et al. panel transcripts could be matched to known genes (CHCHD2, GRINA) using an independent cohort. Neither transcript demonstrated significant cross-study signals within our re-analysis. The final member of the panel (a study-specific StringTie assembled transcript ID) cannot be replicated in terms of its structural characteristics in any other dataset.

## [8] (Abstract)

Conclusions: The whole-blood transcriptomic changes associated with T2DM, both coding and non-coding, do not produce a consistent, statistically significant signal across multiple independent cohorts at present public sample size levels. In addition to extending the findings of Tkachenko et al. regarding heterogeneity using a more rigorous test than those previously used for lncRNAs, this also applies the same principles to lncRNAs as a whole. We have compiled a short, exploratory, transparently selected candidate list which is supported by cross-cohort directional evidence and contains cohesive regulatory hypothesis; we view this list as a target for a larger and adequately powered follow up study rather than as validated biomarkers.

## [9] (Abstract)

Keywords: type 2 diabetes; whole-blood transcriptome; long non-coding RNA; cross-study meta-analysis; replication; Stouffer's method; biomarker; transcription factor motif

## [10] (1. Introduction)

1. Introduction

## [11] (1. Introduction)

Type 2 diabetes mellitus (T2DM) has a body-wide, systemic problem with how it processes energy and defends itself from infections. Most of these issues can be seen in the blood cells that circulate throughout the body. Whole-blood transcriptomics has been identified as a particularly attractive bio-specimen for use in the identification of biomarkers; this is because it eliminates the need for invasive procedures such as biopsy of pancreatic islets, while at the same time allowing researchers to evaluate the contribution of immune cells (monocyte activation, NLRP3 inflammasome priming, neutrophil involvement) that are believed to play a critical role in the pathogenesis of T2DM. In real-world settings, individual studies that use whole blood to examine gene expression in type 2 diabetes (T2DM) are often quite small, use different methods to generate data, and often do not agree on which genes are being altered.

## [12] (1. Introduction)  [citation field]

Tkachenko et al. (2025) studied this issue by performing a meta-analysis on eight publicly available whole blood cohorts from individuals with Type 2 Diabetes Mellitus (T2DM) [1]. The authors combined a newly created discovery cohort (GSE280402) along with seven other publically available data sets, and then used ComBat-seq to correct for batch effects. Finally, they performed a pooled mixed-effects analysis using variance Partition. The researchers identified 2,065 genes that showed differential expression; 713 of these were "integration-driven discoveries" that would have been unobservable in each individual cohort. At the same time, they were honest about "the very small number of overlapping genes from different studies," noting that there were only five genes (FBLN2, TPCN1, PC, SHANK1, PLD4) that were consistently down-regulated across three or more cohorts. Their analysis focused solely on protein-coding genes.

## [13] (1. Introduction)  [citation field]

Long noncoding RNA (lncRNA) molecules have been identified as having roles in gene expression, chromatin state and immune response signaling. In addition, an increasing body of research has shown that lncRNAs play a role in the development of Type 2 Diabetes Mellitus (T2DM). Wang et al. (2026) developed a three lncRNA based blood biomarker panel (ENST00000473095, MSTRG.90147.1, and ENST00000531992; combined AUC = 0.73) based upon a discovery/validation study with a limited number of subjects (8+8 / 85+85) that was validated against single cell RNA sequencing of pancreatic tissue. However, the study sample size was significantly less than that required to consistently detect signals in this tissue as indicated by cross-study meta-analyses [2].

## [14] (1. Introduction)

The present study addresses two issues which have not been simultaneously studied in the current literature: (1) if pooling public whole blood cohorts of Tkachenko et al. size, however, limited to those genes whose replicability across studies was verified rather than pooled aggregate power, would result in a lncRNA specific signal similar to that found with protein coding genes; and (2) if a recently developed small-cohort lncRNA biomarker panel will display any evidence of cross-cohort signal when evaluated against public available independent data, to the extent possible.

## [15] (2. Methods)

2. Methods

## [16] (2.1 Data sources)

2.1 Data sources

## [17] (2.1 Data sources)  [citation field]

All eight public whole blood type 2 diabetes RNA sequencing (RNA-seq) datasets that have been made available via the National Center for Biotechnology Information (NCBI) Gene Expression Omnibus [3], were included based on the cohorts identified by Tkachenko et al. (2025): GSE221521, GSE280402, GSE154881, GSE153315, GSE185011, GSE184050, GSE181143, and GSE114192. The first dataset is GSE280402, which was collected by Tkachenko et al. (2025). They used this dataset in their own research and also deposited seven other datasets into the NCBI Gene Expression Omnibus (GEO). Table 1 provides per-cohort sample sizes (after data cleaning) along with the original source publication for each cohort when there is a link from the cohort's entry in GEO to a peer-reviewed publication. GSE154881 and GSE153315 do not list a peer-reviewed publication in their GEO metadata and so were cited using their respective accession numbers.

## [18] (2.1 Data sources)

Table 1. Cohort sample sizes after removing TB comorbidities, other disease complications, and repeat measures from the same longitudinal time points, as well as the cohort's initial publication if it has a reference within its GEO entry. Total: 244 T2D; 222 controls (n = 466).

## [19] (2.1 Data sources)

Accession

## [20] (2.1 Data sources)

T2D

## [21] (2.1 Data sources)

Control

## [22] (2.1 Data sources)

Notes

## [23] (2.1 Data sources)

Source

## [24] (2.1 Data sources)

GSE221521

## [25] (2.1 Data sources)

74

## [26] (2.1 Data sources)

50

## [27] (2.1 Data sources)

Whole-blood RNA-seq

## [28] (2.1 Data sources)  [citation field]

[4]

## [29] (2.1 Data sources)

GSE280402

## [30] (2.1 Data sources)

8

## [31] (2.1 Data sources)

8

## [32] (2.1 Data sources)

Transcript-level (ENST) resolution; Tkachenko et al.'s own discovery cohort

## [33] (2.1 Data sources)  [citation field]

[1]

## [34] (2.1 Data sources)

GSE154881

## [35] (2.1 Data sources)

5

## [36] (2.1 Data sources)

5

## [37] (2.1 Data sources)

Excl. diabetic nephropathy subgroup

## [38] (2.1 Data sources)

GEO only, no linked publication

## [39] (2.1 Data sources)

GSE153315

## [40] (2.1 Data sources)

20

## [41] (2.1 Data sources)

10

## [42] (2.1 Data sources)

—

## [43] (2.1 Data sources)

GEO only, no linked publication

## [44] (2.1 Data sources)

GSE185011

## [45] (2.1 Data sources)

5

## [46] (2.1 Data sources)

5

## [47] (2.1 Data sources)

FPKM; excl. DR/DPN/DN complication subgroups

## [48] (2.1 Data sources)  [citation field]

[5]

## [49] (2.1 Data sources)

GSE184050

## [50] (2.1 Data sources)

25

## [51] (2.1 Data sources)

33

## [52] (2.1 Data sources)

Baseline timepoint only (excl. follow-up)

## [53] (2.1 Data sources)  [citation field]

[6]

## [54] (2.1 Data sources)

GSE181143

## [55] (2.1 Data sources)

55

## [56] (2.1 Data sources)

75

## [57] (2.1 Data sources)

Non-TB, baseline only, 3 sites (2 India, 1 Brazil; of 560 total samples)

## [58] (2.1 Data sources)  [citation field]

[7]

## [59] (2.1 Data sources)

GSE114192

## [60] (2.1 Data sources)

52

## [61] (2.1 Data sources)

36

## [62] (2.1 Data sources)

Non-TB DM_only vs Healthy_Control; 4 countries

## [63] (2.1 Data sources)  [citation field]

[8]

## [64] (2.1 Data sources)

Figure 1. Sample sizes per cohort (Control vs T2D), sorted by total n.

## [65] (2.2 Per-cohort exclusions)

2.2 Per-cohort exclusions

## [66] (2.2 Per-cohort exclusions)

GSE154881: DN samples deleted; T2D samples vs. healthy controls retained. GSE185011: Diabetic retinopathy, peripheral neuropathy, and nephropathy subgroups removed. GSE184050: only the first event for each subject at both baseline and follow-up was kept. GSE181143 is a comorbidity study involving 560 individuals who were enrolled from three different locations (two in India, and one in Brazil). The study included only those participants who did not have tuberculosis and had a baseline sample taken at time point 0. There were 130 individuals out of the 560 included in the study that met these criteria. GSE114192 is a multi-national research project investigating the co-occurrence of tuberculosis and diabetes in four countries (Romania, South Africa, Indonesia, and Peru). The focus of this research was on comparing DM_only (diabetes only) versus Healthy_Control (healthy controls). All individuals who were diagnosed with tuberculosis, or had an inconclusive diagnosis of tuberculosis, were excluded from the analysis. This resulted in the exclusion of 88 out of 289 total samples.

## [67] (2.3 Normalisation and differential expression)

2.3 Normalisation and differential expression

## [68] (2.3 Normalisation and differential expression)  [citation field]

Raw RNA-seq counts were size factor normalized (median of ratios, DESeq2 style) [9] before being converted into log2(x+1). Already normalized cohorts (FPKM, DESeq2 normalized counts) were only converted into log2. Within every cohort, T2D vs Control was tested per gene using Welch's t-test (Welch, 1947) based on the resulting values [10].

## [69] (2.4 Cross-study meta-analysis)

2.4 Cross-study meta-analysis

## [70] (2.4 Cross-study meta-analysis)  [citation field]

The per-cohort p-values were combined via Stouffer's inverse normal method, formally referred to as Whitlock's (2005) weighted Z-method. Each cohort was weighted based upon the square root of the number of samples in that cohort, and the sign of the t-statistic for each cohort was taken. The concordance-discounted mean effect size was determined as the variance weighted mean log2FC times (2 x concordance_fraction - 1), which penalized genes that did not have consistent directions across the cohorts. All genes that were analyzed in fewer than three cohorts were removed from the combined analysis. A Benjamini-Hochberg FDR correction [11] was performed across all genes that met the criteria for inclusion into the combined analysis (n = 39,541).

## [71] (2.4 Cross-study meta-analysis)

This method of analysis was selected on purpose rather than the ComBat-seq-style approach of combining all eight cohorts into a single matrix which has been batch-corrected. Each cohort used different platforms (e.g., microarray vs RNA-seq), different sample types (e.g., blood vs tissue), and different protocols (e.g., extraction vs library prep) and therefore could not be normalized using a common method. Combining the eight cohorts into a single analysis would create "significant" genes which were based upon either one or two of the largest and most unique cohorts, rather than finding true biological differences between the cohorts. On the other hand, the cohort-by-cohort then combined analysis is inherently more conservative; therefore, for a gene to become statistically significant, it must show similar results across several separate analyses.

## [72] (2.5 Biotype classification)

2.5 Biotype classification

## [73] (2.5 Biotype classification)  [citation field]

Genes were annotated based on the entire GENCODE v44 human gene annotation (62,700 gene records, 18,866 lncRNA biotype) [12], rather than a heuristic name based filter (e.g., “LINC” prefix matching) as this would result in missing unnamed lncRNA loci and misclassifying protein coding antisense neighbors.

## [74] (2.6 Promoter motif analysis)

2.6 Promoter motif analysis

## [75] (2.6 Promoter motif analysis)  [citation field]

The nine most promising candidates for further investigation were used as query terms to retrieve a 2000 base pair region upstream of their transcription start sites and 200 base pairs downstream of these sites, using the Ensembl REST API [13]. Both DNA strands for each retrieved region were then searched using each of the 769 position weight matrices representing transcription factors found in HOCOMOCO v11 [14]. A regulatory hypothesis was reported if a motif had a match score at least equal to 85 percent of the maximum possible score for that specific motif. This approach creates hypotheses about regulation, possible interactions rather than providing direct evidence of an actual regulatory event, as this requires validation by either ChIP-seq, ATAC-seq, or reporter assays.

## [76] (2.7 Wang et al. (2026) panel replication check)

2.7 Wang et al. (2026) panel replication check

## [77] (2.7 Wang et al. (2026) panel replication check)

Three transcript IDs (ENST00000473095, MSTRG.90147.1, ENST00000531992) identified in Wang et al., were used to search the raw transcript-level (ENST-indexed) expression matrix of GSE280402, the sole cohort in our study that maintained transcript-level resolution before gene symbol collapsing. We subsequently evaluated the gene-level meta-analysis findings from all successfully mapped transcripts.

## [78] (3. Results)

3. Results

## [79] (3.1 No gene reaches genome-wide significance)

3.1 No gene reaches genome-wide significance

## [80] (3.1 No gene reaches genome-wide significance)

In addition to being evaluated in three or more cohorts, none of the 39,541 genes tested reached statistical significance (p < 0.05 after adjusting for multiple testing); the highest significance level was achieved by the gene ENSG00000261799 which is an uncharacterized long non-coding RNA (lncRNA) locus with a p-adjusted value of 0.126. This lack of significance was consistent whether the gene set was limited to lncRNA biotypes (0 out of 7,393) or protein coding biotypes (0 out of 19,178) (Figure 2). Furthermore, there was no systematic inflation or deflation observed in the p-value distribution compared to what would be expected under the null hypothesis (genomic inflation factor λ = 1.08; Figure 3). Therefore, the absence of statistically significant genes is most likely due to heterogeneity among the studies being analyzed and not due to a miscalibrated statistical test.

## [81] (3.1 No gene reaches genome-wide significance)

Figure 2. Meta-analysis volcano plot, color-coded by GENCODE biotype. The top eight nominally significant genes are indicated by leader lines; however, none of these genes met the padj<0.05 cutoff.

## [82] (3.1 No gene reaches genome-wide significance)

Figure 3. QQ plot of P-values calibration. A genomic inflation value of lambda = 1.08 indicates that the null result is not due to a calibration artifact.

## [83] (3.2 Exploratory candidates)

3.2 Exploratory candidates

## [84] (3.2 Exploratory candidates)

Several genes had very strong nominal significance and had high cross-cohort directionally concordant results, but none of these genes achieved FDR significance (Table 2; Figure 4). The top four genes identified as significantly associated with survival in all eight studies (with at least 75 percent agreement across the studies, and nominal P values less than.0002) include EPHA2, LAS1L, TM9SF4 and ZBED3. This was a larger group of genes than what was identified using a seven-study subset prior to the addition of GSE114192.

## [85] (3.2 Exploratory candidates)

Table 2. The exploratory candidates listed in the text are ordered based upon the results of the meta-analysis p-value. A complete listing of the ranking order of the 39,541 tested genes is found in the "data/tables/meta_analysis_deg_*.csv" file. Padj values are provided to illustrate that no candidate achieved a padj value less than 0.05.

## [86] (3.2 Exploratory candidates)

Gene

## [87] (3.2 Exploratory candidates)

Biotype

## [88] (3.2 Exploratory candidates)

Cohorts

## [89] (3.2 Exploratory candidates)

Mean log2FC

## [90] (3.2 Exploratory candidates)

Concordance

## [91] (3.2 Exploratory candidates)

p (meta)

## [92] (3.2 Exploratory candidates)

padj (meta)

## [93] (3.2 Exploratory candidates)

ENSG00000261799

## [94] (3.2 Exploratory candidates)

lncRNA

## [95] (3.2 Exploratory candidates)

3

## [96] (3.2 Exploratory candidates)

−0.65

## [97] (3.2 Exploratory candidates)

100%

## [98] (3.2 Exploratory candidates)

3.5×10⁻⁶

## [99] (3.2 Exploratory candidates)

0.126

## [100] (3.2 Exploratory candidates)

H2AFY

## [101] (3.2 Exploratory candidates)

protein-coding

## [102] (3.2 Exploratory candidates)

3

## [103] (3.2 Exploratory candidates)

−0.66

## [104] (3.2 Exploratory candidates)

100%

## [105] (3.2 Exploratory candidates)

6.4×10⁻⁶

## [106] (3.2 Exploratory candidates)

0.126

## [107] (3.2 Exploratory candidates)

EPHA2

## [108] (3.2 Exploratory candidates)

protein-coding

## [109] (3.2 Exploratory candidates)

8

## [110] (3.2 Exploratory candidates)

−0.50

## [111] (3.2 Exploratory candidates)

75%

## [112] (3.2 Exploratory candidates)

8.6×10⁻⁵

## [113] (3.2 Exploratory candidates)

0.398

## [114] (3.2 Exploratory candidates)

LAS1L

## [115] (3.2 Exploratory candidates)

protein-coding

## [116] (3.2 Exploratory candidates)

8

## [117] (3.2 Exploratory candidates)

−0.25

## [118] (3.2 Exploratory candidates)

100%

## [119] (3.2 Exploratory candidates)

9.8×10⁻⁵

## [120] (3.2 Exploratory candidates)

0.398

## [121] (3.2 Exploratory candidates)

TM9SF4

## [122] (3.2 Exploratory candidates)

protein-coding

## [123] (3.2 Exploratory candidates)

8

## [124] (3.2 Exploratory candidates)

−0.38

## [125] (3.2 Exploratory candidates)

88%

## [126] (3.2 Exploratory candidates)

1.2×10⁻⁴

## [127] (3.2 Exploratory candidates)

0.398

## [128] (3.2 Exploratory candidates)

LINC02044

## [129] (3.2 Exploratory candidates)

lncRNA

## [130] (3.2 Exploratory candidates)

5

## [131] (3.2 Exploratory candidates)

−0.34

## [132] (3.2 Exploratory candidates)

100%

## [133] (3.2 Exploratory candidates)

1.9×10⁻⁴

## [134] (3.2 Exploratory candidates)

0.398

## [135] (3.2 Exploratory candidates)

ZBED3

## [136] (3.2 Exploratory candidates)

protein-coding

## [137] (3.2 Exploratory candidates)

8

## [138] (3.2 Exploratory candidates)

−0.35

## [139] (3.2 Exploratory candidates)

100%

## [140] (3.2 Exploratory candidates)

1.9×10⁻⁴

## [141] (3.2 Exploratory candidates)

0.398

## [142] (3.2 Exploratory candidates)

GABPB1-AS1

## [143] (3.2 Exploratory candidates)

lncRNA

## [144] (3.2 Exploratory candidates)

8

## [145] (3.2 Exploratory candidates)

+0.26

## [146] (3.2 Exploratory candidates)

100%

## [147] (3.2 Exploratory candidates)

4.1×10⁻⁴

## [148] (3.2 Exploratory candidates)

0.398

## [149] (3.2 Exploratory candidates)

TPCN1

## [150] (3.2 Exploratory candidates)

protein-coding

## [151] (3.2 Exploratory candidates)

8

## [152] (3.2 Exploratory candidates)

−0.38

## [153] (3.2 Exploratory candidates)

88%

## [154] (3.2 Exploratory candidates)

4.7×10⁻⁴

## [155] (3.2 Exploratory candidates)

0.398

## [156] (3.2 Exploratory candidates)

SIGLEC17P

## [157] (3.2 Exploratory candidates)

lncRNA (pseudogene)

## [158] (3.2 Exploratory candidates)

8

## [159] (3.2 Exploratory candidates)

−0.39

## [160] (3.2 Exploratory candidates)

88%

## [161] (3.2 Exploratory candidates)

1.7×10⁻³

## [162] (3.2 Exploratory candidates)

0.563

## [163] (3.2 Exploratory candidates)

Figure 4. For each cohort, the log2 fold-change is shown for the top 15 genes as potential exploratory markers (gray = not assessed in that cohort). Most rows display similar colors among all cohorts even though none of the individual genes were statistically significant using FDR, this is what we used to identify which genes would be most likely to provide additional evidence toward our hypotheses in Table 2.

## [164] (3.3 Literature candidate genes largely unsupported)

3.3 Literature candidate genes largely unsupported

## [165] (3.3 Literature candidate genes largely unsupported)

There were no nominal significant findings for any of the genes that are part of the blood-insulin-resistance gene signature from BIRTHS and have been identified by others as being associated with insulin resistance (S100A8, S100A9, TXNIP, IL1B, NLRP3, CCL2, IRS1, PPARGC1A, ADIPOR1, IL10, FOXO1, TFAM). The two genes with the lowest p-values were S100A8 (p=0.11) and ADIPOR1 (p=0.072). Of Tkachenko et al.'s five "consistent" genes, only TPCN1 reached near-significance in this independent and weighted re-analysis (p=4.7x10^-4, padj=0.40); none of the remaining four genes (FBLN2, PC, SHANK1, PLD4) reached near-significance.

## [166] (3.4 Promoter motif analysis)

3.4 Promoter motif analysis

## [167] (3.4 Promoter motif analysis)

The promoter of TPCN1 contained motifs for three well-known metabolic nuclear receptors, PPARA, NR1H4 (FXR), and VDR; while the SIGLEC17P promoter also contained an NR1H4 motif. The ZBED3 gene contained a HIF1A motif that is associated with a response to hypoxic and/or metabolic stress conditions. The reported hypotheses are intended to guide follow-up experiments on potential regulatory mechanisms (such as using luciferase reporters or chromatin immunoprecipitation [ChIP]), rather than demonstrating actual regulatory relationships.

## [168] (3.4 Promoter motif analysis)

Table 3. Transcription factor binding sites (motifs) analyzed within the promoter regions of potential target genes (HOCOMOCO v11, ≥85% of each motif's maximum position weight matrix score; -2000/+200bp centered at the gene's annotated transcription start site). "Position" refers to the distance in base pairs (bp) from the beginning of the scanned region; it does not refer to a genomic location. Results for each of the 9 genes studied (90 potential binding site locations) can be found in data/tables/promoter_motif_hits.csv.

## [169] (3.4 Promoter motif analysis)

Gene

## [170] (3.4 Promoter motif analysis)

TF motif

## [171] (3.4 Promoter motif analysis)

Position (bp)

## [172] (3.4 Promoter motif analysis)

Strand

## [173] (3.4 Promoter motif analysis)

Score (frac. of max PWM)

## [174] (3.4 Promoter motif analysis)

TPCN1

## [175] (3.4 Promoter motif analysis)

PPARA

## [176] (3.4 Promoter motif analysis)

2047

## [177] (3.4 Promoter motif analysis)

−

## [178] (3.4 Promoter motif analysis)

1.00

## [179] (3.4 Promoter motif analysis)

TPCN1

## [180] (3.4 Promoter motif analysis)

NR1H4 (FXR)

## [181] (3.4 Promoter motif analysis)

2046

## [182] (3.4 Promoter motif analysis)

−

## [183] (3.4 Promoter motif analysis)

1.00

## [184] (3.4 Promoter motif analysis)

TPCN1

## [185] (3.4 Promoter motif analysis)

VDR

## [186] (3.4 Promoter motif analysis)

78

## [187] (3.4 Promoter motif analysis)

+

## [188] (3.4 Promoter motif analysis)

1.00

## [189] (3.4 Promoter motif analysis)

SIGLEC17P

## [190] (3.4 Promoter motif analysis)

NR1H4 (FXR)

## [191] (3.4 Promoter motif analysis)

1487

## [192] (3.4 Promoter motif analysis)

+

## [193] (3.4 Promoter motif analysis)

1.00

## [194] (3.4 Promoter motif analysis)

ZBED3

## [195] (3.4 Promoter motif analysis)

HIF1A

## [196] (3.4 Promoter motif analysis)

1235

## [197] (3.4 Promoter motif analysis)

−

## [198] (3.4 Promoter motif analysis)

1.00

## [199] (3.5 Wang et al. panel: partial, negative replication signal)

3.5 Wang et al. panel: partial, negative replication signal

## [200] (3.5 Wang et al. panel: partial, negative replication signal)

The GSE280402 raw transcript data includes two transcripts (ENST00000473095 and ENST00000531992) corresponding to the protein-coding CHCHD2 and GRINA loci respectively. The transcripts in the panel may represent non-coding isoforms of each locus, but we cannot confirm whether they are non-coding isoforms because we do not have transcript-level GENCODE annotation to reference in order to determine if they are indeed non-coding. In addition, neither CHCHD2 nor GRINA were listed as the most significant genes in the meta-analysis. MSTRG.90147.1, a novel transcript identified by Wang et al. (using StringTie) and unique to their assembly, does not have a similar ID in any public dataset annotated with GENCODE; therefore, it cannot be validated with other external data without first processing their raw reads through the same assembly pipeline used to generate the ID, a limitation inherent to using unannotated novel-transcript identifiers as candidate biomarkers.

## [201] (4. Discussion)

4. Discussion

## [202] (4. Discussion)

The purpose of this research was to see if adding a genome-wide layer of long non-coding RNAs (lncRNAs), which is similar in scope to the largest published protein-coding analysis, to a cross-study whole blood meta-analysis for Type 2 Diabetes Mellitus (T2DM), would identify signals that could be reproduced. No gene, whether coding or non-coding, had a p-value that was statistically significant at a genome-wide level using a conservative, replication-focused test; therefore, the calibration check (λ=1.08) confirms that the lack of significance was not due to an incorrect or too liberal statistical test. The discovery that there is little overlap among the results of different studies is also an interesting finding in its own right; it demonstrates that Tkachenko et al.'s findings about low cross-study overlap apply to a more stringent purpose-built replication experiment and that the same type of heterogeneity exists for lncRNA, a class of molecules that has never been tested in such numbers or in the same way in this tissue.

## [203] (4. Discussion)

The discrepancy in Tkachenko et al.'s findings (2,065 differentially expressed genes) is due to methodological differences rather than factual discrepancies; Tkachenko et al. utilized a pooled mixed model method that gained strength from aggregating the sample sizes of all cohorts, potentially identifying genes that were influenced by only one or two very large, non-representative cohorts. In contrast, the current study required a gene to demonstrate a consistent directional signal across several independently conducted studies prior to pooling evidence, a more stringent criterion, as Tkachenko et al. recognized as a limitation of their own field: "extremely poor overlap of DEGs identified in various studies."

## [204] (4. Discussion)

The exploratory candidates listed in Table 2 should be considered as putative biomarkers. The reasons they have merit include: (a) They were nominally significant at levels far greater than would be expected by chance given that there were 39,541 tests conducted independently; (b) They exhibited directionally consistent patterns of expression across at least four different countries and with various sequencing methods, which suggests that their consistency may not be due solely to a batch effect or technical error; and (c), for TPCN1 and SIGLEC17P, they demonstrated a logical, non-random motif pattern (PPARA, NR1H4/FXR, VDR, known regulatory factors involved in both lipid and carbohydrate metabolism) that was not selected post-hoc from a larger group of candidate genes. These collectively suggest that these genes deserve further evaluation in a larger, better-powered validation study, rather than assuming that each individual gene has been definitively identified.

## [205] (4. Discussion)

The Wang et al. panel replication check highlights a wider methodological issue within the area: a biomarker panel based upon study-specific novel-assembly transcript identifiers (MSTRG.90147.1 in this instance) cannot be replicated, even in theory, by any other study that has not re-analyzed the same raw reads with the same assembly pipeline. Biomarker panels that are being tested for external validity should be anchored to stable, annotated identifiers (GENCODE/Ensembl transcripts or genes) so that independent research groups can evaluate them using publicly available data; as it was possible for two of the three components of the panel in this example.

## [206] (4.1 Limitations)

4.1 Limitations

## [207] (4.1 Limitations)

(1) The use of no formal cross-platform batch correction is a deliberate methodological decision (Section 2.4) that will limit direct comparability with other pooled mixed-model approaches, such as Tkachenko et al., on a gene-by-gene basis. (2) Due to the unavailability of clinical severity metadata for most cohorts' publicly available GEO data sets, it was necessary to conduct a binary T2D-versus-control analysis instead of a dose-response analysis. (3) Only GSE280402 provided transcript-level resolution which limited the ability to comprehensively evaluate the Wang et al. panel. (4) The identification of promoter motifs is based upon computational prediction and does not represent experimentally verified regulatory interactions. (5) Per-cohort exclusion criteria (TB status, complication subgrouping, selection of baseline-only timepoints) were consistently applied across a diverse group of studies that were originally conducted for different reasons (T2DM cohorts, TB/DM co-morbidity cohorts); although documented and reproducible, these decisions were not verified independently against each source study's quality-control pipeline.

## [208] (5. Conclusions)

5. Conclusions

## [209] (5. Conclusions)

A conservative, replication-based meta-analysis of eight independent public T2DM whole-blood transcriptomic cohorts (466 samples, 4+ countries) failed to identify any gene, whether coding or non-coding, with a genome-wide-significant, consistently reproducible signal in a well-calibrated test. This negative finding represents a significant contribution: It expands upon a recent finding of low cross-study DEG overlap in T2DM blood to a purpose-built replication test and to lncRNAs specifically, and it demonstrates that neither an established literature biomarker gene set (BIRTHS) nor a recently proposed 3-lncRNA panel (Wang et al., 2026) exhibit supporting cross-cohort signal in independent reanalysis. A limited number of exploratory candidate genes — EPHA2, TPCN1, ZBED3, GABPB1-AS1, SIGLEC17P, and LINC02044, exhibit nominal significance, cross-cohort directional concordance, and, for two loci, a coherent metabolic nuclear receptor motif signature; these genes represent potential targets for a dedicated, adequately powered validation study, rather than as established results.

## [210] (Funding)

Funding

## [211] (Funding)

This research received no external funding.

## [212] (Funding)

Ethics Statement

## [213] (Funding)

This is a secondary analysis of publicly available de-identified human gene expression data from the NCBI Gene Expression Omnibus (GEO; accessions listed in Table 1). No additional human participants’ data have been collected. Ethical approval and subject consent for each study were obtained by, and are documented in, the original studies (Table 1 and References). Therefore, no additional institutional review was necessary for this secondary, completely de-identified re-analysis.

## [214] (Funding)

Data and Code Availability

## [215] (Funding)

All of the code, analyzed data, meta-analyses tables, figures, and the HOCOMOCO/GENCODE reference files which were utilized in this study can be found on a public repository on GitHub (https://github.com/usamamanzoor1121-pixel/t2d-blood-lncrna) under the MIT License. Nextflow (main.nf) is used to orchestrate the pipeline and was verified to complete its entire process (5 of 5 steps completed; 17 minutes 40 seconds) successfully. To ensure the ability to exactly reproduce the results presented in this paper, all dependency versions have been specified within the file requirements.txt. While raw data from GEO are not being distributed, they can be obtained through the accession numbers listed in Table 1.

## [216] (Conflicts of Interest)

Conflicts of Interest

## [217] (Conflicts of Interest)

The author declares no conflict of interest.

## [218] (References)

References

## [219] (References)

4. NCBI Gene Expression Omnibus. GSE154881. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154881 (No associated peer-reviewed publication was identified in the GEO record at the time of this analysis; cited by accession. Accessed September 2026.)

## [220] (References)

5. NCBI Gene Expression Omnibus. GSE153315. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153315 (No associated peer-reviewed publication was identified in the GEO record at the time of this analysis; cited by accession. Accessed September 2026.)

## [221] (References)  [citation field]

1.Tkachenko AA, Tonyan ZN, Nasykhova YA, Barbitoff YA, Renev IN, Danilova MM, et al. Cross-Study Meta-Analysis of blood transcriptomes in type 2 diabetes. International Journal of Molecular Sciences. 2025;26(24):12046.

## [222] (References)  [citation field]

2.Wang Y, Qu Y, Dong M, Zhang Y, Zhao N, Song S, et al. Integrated transcriptome and single-cell sequencing analysis identify blood-pancreas shared lncRNA biomarkers in new-onset T2DM. PLoS One. 2026;21(3):e0345359.

## [223] (References)  [citation field]

3.Clough E, Barrett T, Wilhite SE, Ledoux P, Evangelista C, Kim IF, et al. NCBI GEO: archive for gene expression and epigenomics data sets: 23-year update. Nucleic acids research. 2024;52(D1):D138-D44.

## [224] (References)  [citation field]

4.Xiang Z-Y, Chen S-L, Qin X-R, Lin S-L, Xu Y, Lu L-N, et al. Changes and related factors of blood CCN1 levels in diabetic patients. Frontiers in Endocrinology. 2023;14:1131993.

## [225] (References)  [citation field]

5.Zhu H, Chen Y-m, Gong W-k, Lai J-b, Yao B-b, Zhao Z-j, et al. Shared and specific biological signalling pathways for diabetic retinopathy, peripheral neuropathy and nephropathy by high-throughput sequencing analysis. Diabetes and Vascular Disease Research. 2022;19(4):14791641221122918.

## [226] (References)  [citation field]

6.Chen H-H, Petty LE, North KE, McCormick JB, Fisher-Hoch SP, Gamazon ER, et al. Novel diabetes gene discovery through comprehensive characterization and integrative analysis of longitudinal gene expression changes. Human Molecular Genetics. 2022;31(18):3191-205.

## [227] (References)  [citation field]

7.Queiroz AT, Vinhaes CL, Fukutani ER, Gupte AN, Kumar NP, Fukutani KF, et al. A multi-center, prospective cohort study of whole blood gene expression in the tuberculosis-diabetes interaction. Sci Rep. 2023;13(1):7769.

## [228] (References)  [citation field]

8.Eckold C, Kumar V, Weiner J, Alisjahbana B, Riza A-L, Ronacher K, et al. Impact of intermediate hyperglycemia and diabetes on immune dysfunction in tuberculosis. Clinical infectious diseases. 2021;72(1):69-78.

## [229] (References)  [citation field]

9.Anders S, Huber W. Differential expression analysis for sequence count data. Nature Precedings. 2010:1-.

## [230] (References)  [citation field]

10.Welch BL. The generalization of ‘STUDENT'S’problem when several different population varlances are involved. Biometrika. 1947;34(1-2):28-35.

## [231] (References)  [citation field]

11.Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. Journal of the Royal statistical society: series B (Methodological). 1995;57(1):289-300.

## [232] (References)  [citation field]

12.Frankish A, Carbonell-Sala S, Diekhans M, Jungreis I, Loveland JE, Mudge JM, et al. GENCODE: reference annotation for the human and mouse genomes in 2023. Nucleic acids research. 2023;51(D1):D942-D9.

## [233] (References)  [citation field]

13.Yates A, Beal K, Keenan S, McLaren W, Pignatelli M, Ritchie GR, et al. The Ensembl REST API: Ensembl data for any language. Bioinformatics. 2015;31(1):143-5.

## [234] (References)  [citation field]

14.Kulakovskiy IV, Vorontsov IE, Yevshin IS, Sharipov RN, Fedorova AD, Rumynskiy EI, et al. HOCOMOCO: towards a complete collection of transcription factor binding models for human and mouse via large-scale ChIP-Seq analysis. Nucleic acids research. 2018;46(D1):D252-D9.