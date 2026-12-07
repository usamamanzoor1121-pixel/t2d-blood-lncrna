# Cohort, method and annotation sensitivity of cross-study transcriptomic replication: a reproducibility assessment in seven public whole-blood type 2 diabetes cohorts

---

Usama Manzoor¹, Ayesha Khalid², Yulia A. Medvedeva³

¹Jinnah Sindh Medical University. ²Lahore College for Women University.
³Muhammad Bin Zaid University of Artificial Intelligence.

---

**Running title:** Reproducibility of cross-study whole-blood transcriptomic replication

---

## Abstract

Cross-study reanalysis of public gene-expression data is now a standard route
to candidate biomarkers, but the extent to which such conclusions depend on
analytical choices rather than on biology is rarely measured. We treat one
published multi-cohort question, whether whole blood carries a reproducible
long non-coding RNA (lncRNA) signal for type 2 diabetes (T2D), as a testbed
for that measurement. Using seven public whole-blood cohorts (456 samples; 239
T2D, 217 control), we re-derive every per-cohort estimate from primary
expression matrices and then vary, one factor at a time, the
differential-expression method, the replication criterion, the inclusion of
each cohort, the handling of gene identifiers and the adjustment for
blood-cell composition. No gene reaches genome-wide significance under the
published Stouffer-with-concordance criterion in any of its four variants (0
of 15,096 evaluable genes), in a test with no global p-value inflation (λ =
1.08). A more sensitive fixed-effect synthesis does return significant genes,
yet no gene in any track met the stringent *highly stable* criterion
(significant in the full analysis and in all seven leave-one-out analyses,
with the effect within ±25%), although **60 distinct protein-coding genes and
one lncRNA (BAIAP2-DT)** met the weaker *moderately stable* criterion (≥5 of
7); and removing the single most influential cohort multiplies discoveries
tenfold while replacing roughly 90% of the list. A 1,000-replicate simulation
shows why: applying Benjamini–Hochberg within coverage stratum raises the
family-wise error rate roughly fourfold under a complete null, and under
cohort-specific confounding every criterion except a directional-concordance
gate loses false-discovery control, a gate that cannot in turn declare any
gene measured in fewer than six cohorts, which excludes 75.7% of evaluable
lncRNAs. Cell-composition adjustment removes 75–98% of within-cohort signal.
The lncRNA conclusion is limited by testability rather than by a demonstrated
biological null. We report the sensitivities rather than a biomarker.

---

**Keywords:** reproducibility; cross-study transcriptomics; replication criteria; false-discovery control; public data reanalysis; long non-coding RNA; cell-composition confounding; type 2 diabetes

---

## 1. Introduction

Public transcriptomic archives make cross-study reanalysis cheap, and the number
of multi-cohort expression studies reporting candidate biomarkers has grown
accordingly. What has not grown at the same rate is the practice of reporting
how much of a conclusion depends on the analytical choices made along the way:
which differential-expression method was used, which replication criterion was
applied, which cohorts happened to be available, how gene identifiers were
reconciled across platform generations, and whether cellular composition was
adjusted for. Each of these is a defensible choice, and each can move a gene
list.

This study measures those dependencies on a concrete, recently published
question. Type 2 diabetes mellitus (T2D) involves systemic changes in energy
handling and immune function, much of which is visible in circulating blood
cells. Whole blood is therefore an attractive biomarker tissue: it avoids
invasive sampling and captures the monocyte, inflammasome and neutrophil biology
implicated in disease pathogenesis. In practice, individual whole-blood T2D
expression studies are small, use heterogeneous platforms, and frequently
disagree about which genes change.

Tkachenko et al. (2025) addressed this with a meta-analysis of eight public
whole-blood T2D cohorts [1]. Combining a new cohort (GSE280402) with seven
existing series, applying ComBat-seq batch correction and a pooled mixed-effects
model, they reported 2,065 differentially expressed genes, 713 of them
"integration-driven discoveries" not visible in any single cohort. They were
explicit about the underlying problem: "extremely poor overlap of DEGs
identified in various studies", with only five genes (FBLN2, TPCN1, PC, SHANK1,
PLD4) consistently down-regulated in three or more cohorts. Their analysis
covered protein-coding genes only.

Long non-coding RNAs regulate gene expression, chromatin state and immune
signalling, and have been implicated in T2D. Wang et al. (2026) proposed a
three-lncRNA blood biomarker panel (ENST00000473095, MSTRG.90147.1,
ENST00000531992; combined AUC 0.73) from a discovery/validation design of 8+8
and 85+85 subjects, supported by pancreatic single-cell data [2]. The lncRNA
biotype is a useful stress test for cross-study methods precisely because its
annotation is sparser and less stable than that of protein-coding genes, so
coverage and identifier effects that are marginal for coding genes become
dominant.

We therefore ask three questions, the third of which is the paper's main
contribution. First, whether extending a replication-focused cross-study
analysis to the full lncRNA biotype reveals signal comparable to that reported
for protein-coding genes. Second, whether a recently proposed small-cohort
lncRNA panel shows any cross-cohort support in independent public data. Third,
and generalisably: **how much of any apparent answer survives changing the
analytical choices, and can the replication criteria in common use be
characterised well enough to say which of them should be trusted?**

---

## 2. Methods

This is a secondary analysis of primary expression data from public
cohorts; no new samples were generated and no experimental validation was
performed. The procedures below describe the analysis as conducted. Analyses
that are exploratory rather than confirmatory are identified as such where
they are reported, and the leave-one-cohort-out stability criteria were fixed
before the leave-one-cohort-out analyses were run.

### 2.1 Data sources and cohort scope

Eight GEO series were assembled (466 samples) [3-8,30,31] after excluding tuberculosis-
comorbidity confounds, disease-complication subgroups and duplicate longitudinal
timepoints.

**GSE185011 is PBMC, not whole blood**, per its GEO metadata. Pooling it with
whole-blood cohorts would mix a granulocyte-depleted compartment with
granulocyte-containing ones. It is therefore **excluded from the primary
analysis** and reported only as a separately labelled PBMC sensitivity analysis.
The whole-blood primary analysis uses **7 cohorts, 456 samples (239 T2D, 217
control)**.

**GSE184050's tissue field reads "peripheral blood"**, which does not
distinguish whole blood from PBMC. It is retained as whole blood and flagged
wherever it appears; its removal is reported for every primary result.

### 2.2 Differential expression

Four differential-expression methods were applied where the data permit:
Welch's t-test [10], DESeq2 [9,18], edgeR [19] and limma-voom [20], reference [9] being the negative-binomial count model from which DESeq2
derives. Method eligibility differs by cohort and is not uniform:
GSE185011 (FPKM) and GSE184050 (pre-normalised) have no raw counts, so the three
count-based methods cannot be applied to them without violating their
distributional assumptions; those two cohorts were analysed with
limma-trend [20] and Welch's t-test instead. GSE280402's estimated fractional
counts were rounded to integers.

Coverage of the whole-blood synthesis therefore has a further asymmetry worth
stating plainly. **limma-trend ran in only one whole-blood cohort** (GSE184050,
the other being the excluded PBMC cohort) and a cross-cohort synthesis requires
at least three, so limma-trend results exist but **cannot enter the
meta-analysis**. Six of the seven whole-blood cohorts contribute four methods;
**GSE184050 contributes Welch's t-test alone**. Composition adjustment was
additionally unavailable in three of the eight cohorts (§2.6), so the adjusted
model rests on five.

### 2.3 Gene identifiers and biotype

Genes were classified by full GENCODE v44 biotype [12]. Before any cross-cohort
comparison, identifiers were harmonised to current HGNC symbols [28]: deprecated
symbols were resolved via authoritative `prev_symbol`/`alias_symbol` records,
Ensembl-only loci were retained and flagged, and ambiguous cases were kept and
flagged rather than guessed. A deprecated symbol was renamed only when its
current counterpart was absent from that cohort's own measured set; where both
were present the cohort's quantification had treated them as separate features
and merging them would alter measured values.

### 2.4 Cross-study synthesis

Two criteria are reported side by side and never combined:

- the **published criterion**, Stouffer's inverse-normal method weighted by
  √n with a concordance discount, in four variants (raw vs harmonised
  identifiers; eight cohorts vs whole-blood seven; with and without a binomial
  replication weight);
- a **fixed-effect inverse-variance synthesis**, with Benjamini–Hochberg [11] applied
  within coverage stratum, together with directional concordance scored against
  the exact binomial probability under the correct chance expectation.

No cross-platform pooling of batch-incompatible studies was performed in the
primary analysis. For comparison with pooled designs, a ComBat-seq [22] pooled
analysis was run on the matched cohort and gene set (Table S9).

### 2.5 Power

Minimum detectable effect sizes were computed per cohort from each cohort's own
measured within-group standard deviation and actual group sizes, and the
approximate power of the published Stouffer synthesis was computed across
effect sizes at both nominal and genome-wide thresholds.

### 2.6 Cell composition

Leukocyte composition was estimated by deconvolution. CIBERSORTx was unavailable
(licence and container), so **xCell v1.1.0 [21] was used instead** and the
substitution is disclosed; its panel includes neutrophils, the cell type whose
variation matters most in whole blood. Composition-adjusted differential
expression was run alongside the unadjusted model, and adjustment was refused on
stated statistical grounds for three of eight cohorts rather than forced.

### 2.7 Signature quality, positive controls and simulation

Signature discrimination was assessed with Hobotnica [23] under four devices
reported separately: a matched-length random gene-set null; a selection-aware
null that repeats the gene ranking on permuted labels; nested cross-validation
on held-out samples for the cohorts meeting an n ≥ 30-per-group threshold, with
gene filtering, normalisation and scaling computed on training folds only; and
cross-cohort transfer, in which a signature derived in one cohort is scored on
another cohort's samples. Only the last two are free of selection circularity
(Figures S10, S11, S12, S13, S14). Four tiers of positive control were fixed before
results were examined: sex-differential genes (technical); a neutrophil-granule
gene set (biological, whole blood) [15]; TXNIP (biological, single gene, PBMC
evidence [16], a disclosed tissue mismatch); and erythroid genes (tissue control).
The replication criterion was benchmarked by simulation preserving the observed
group sizes, per-cohort standard-error distributions, coverage distribution and
biotype imbalance.

### 2.8 Stability, enrichment and motif analysis

Leave-one-cohort-out analysis recomputed the synthesis with each cohort removed,
classifying genes by stability thresholds fixed in advance. Functional
enrichment used GO [24,25], KEGG [26] and Reactome [27] with a one-sided
hypergeometric test against **the genes actually eligible** in the
meta-analysis (13,220 protein-coding), not a whole-genome background, with BH
within declared families.

Promoter motif analysis was performed against two background models:
dinucleotide-preserving shuffles [29] of the same promoters, and 200 real
promoters of whole-blood-expressed genes. Benjamini–Hochberg correction was
applied across all 769 HOCOMOCO v11 motifs [14], with motif-similarity
clustering and leave-one-gene-out assessment. Promoter coordinates were taken
from an Ensembl REST [13] gene-level lookup rather than a GENCODE transcript
TSS.

### 2.9 Reproducibility

Dependencies are pinned. Promoter sequences are committed alongside the
code, so the motif step runs offline without live Ensembl REST [13] queries.
Determinism of the randomised components was verified by re-running and
comparing outputs, not assumed.



---

---

## 3. Results

### 3.1 Cohort composition and eligibility

Seven whole-blood cohorts contribute 456 samples (239 T2D, 217 control)
(Table 1, Table S1); GSE185011 (PBMC, 10 samples) is analysed separately.
Gene-level eligibility differs sharply by biotype across these cohorts
(Figure 1). Group sizes are highly
unequal (from 130 samples (55 T2D / 75 control) down to 10 (5/5), with the
largest case group in a different cohort again (74 T2D / 50 control)) which
drives much of what follows.

Method eligibility is not uniform, and the asymmetry is not incidental. Four
methods contribute in six of the seven whole-blood cohorts; **GSE184050
contributes Welch's t-test alone**, because the only other method it could run,
limma-trend, ran in no other whole-blood cohort and so cannot be synthesised
across studies. The adjusted model rests on five cohorts rather than seven. A
gene's evidence base therefore differs by method, by model and by cohort, and
the three are not interchangeable.

### 3.2 The published null is confirmed, and is informative only for larger effects

No gene reached FDR significance under the published criterion in **any** of its
four variants. This is not an artefact of identifier handling or of tissue
mixing: after harmonisation and restriction to whole blood, it remains 0 of
**15,096** evaluable genes (13,220 protein-coding, 984 lncRNA, 892 other;
Figure 2, Table 2). The p-value distribution shows no global inflation (λ = 1.08). **That is a
statement about the marginal distribution of p-values, not about
false-discovery control**: as §3.8 shows by simulation, the same criteria can
return high false-discovery rates under cohort-specific confounding while λ
remains near one. The two properties are independent and are reported
separately throughout.

What the null does **not** establish is biological absence. Power against a
genome-wide threshold is **0.048 at d = 0.3** (1.20-fold) and **0.678 at
d = 0.5** (1.36-fold), rising to 1.000 at d = 0.8 (1.63-fold). The null is
therefore uninformative below roughly 1.3-fold and meaningfully constraining
above roughly 1.6-fold. Several cohorts cannot detect anything at genome-wide
significance at any plausible effect size: at 5 vs 5, the minimum detectable
fold-change exceeds 200.

### 3.3 A more sensitive synthesis finds genes: none of which is stable

A fixed-effect inverse-variance synthesis with BH within coverage stratum
returns **99 protein-coding and 7 lncRNA significant genes**, distinct genes
in the unadjusted model, corresponding to 148 and 10 gene–method rows
respectively. This does not contradict §3.2: it is a different and more
sensitive estimator.

Leave-one-cohort-out analysis then removes the basis for treating that list as a
signature. **No gene in any track reaches "highly stable"**, significant in the
full analysis and in all seven leave-one-out analyses with a stable effect size.
Sixty distinct protein-coding genes are "moderately stable" (≥5 of 7); for the
lncRNA track the figure is **one** (BAIAP2-DT). Removing GSE221521 (the
cohort with the largest case group (74 T2D) and the most influential cohort in
leave-one-out analysis, named as most influential for 87 of the significant rows) multiplies discoveries tenfold and replaces roughly 90% of the list (Jaccard
0.068, DESeq2: 60 significant genes become 726, of which 676 are new;
Figure 3, Table 3).

These are **60 distinct genes, not 82 independent findings**: a gene
qualifying under several differential-expression methods contributes several
gene–method rows. Table 3's note gives the full breakdown.

### 3.4 Cell-composition adjustment substantially attenuates the within-cohort signal

Composition adjustment removes **75–98%** of within-cohort differential-
expression signal, almost identically for coding (88.0%) and non-coding (89.7%)
genes. The adjusted model leaves only **eight** stable protein-coding genes, too few
to support the downstream enrichment analysis; twelve further genes outside the
coding and lncRNA tracks also qualify, and none is an lncRNA. Adjustment was refused for three of eight
cohorts on stated statistical grounds.

This is the single largest qualification on every expression result in this
paper. Unadjusted whole-blood differential expression cannot distinguish a
change in gene regulation within cells from a change in which cells are present.

What the adjustment does and does not show should be stated precisely. It
demonstrates that **most of the apparent within-cohort signal is not
independent of estimated cell composition**, not that composition causes the
signal. The covariates are **xCell enrichment scores, which are relative
estimates inferred from expression rather than measured cell counts**, so they
carry their own error and cannot fully capture the cellular mixture.
Adjustment was also possible in only five of eight cohorts (§2.6). Residual
and unmeasured compositional confounding therefore remain possible in both
directions: the adjusted model may still retain composition-driven signal, and
it may remove genuine cell-intrinsic signal that happens to correlate with the
estimated fractions. Adjusted and unadjusted results are reported separately
throughout and are not combined.

### 3.5 Identifier handling changed the candidate list

Two genes that rank among the highest before harmonisation are identifier artefacts.
**H2AFY** (rank 1) is a symbol-vintage split that resolves to MACROH2A1 under
HGNC, changing its cohort coverage and statistics. **ENSG00000261799** (rank 2),
an uncharacterised locus, depended on the PBMC cohort for its third contributing
study and is not evaluable in whole blood alone. The uncorrected-p candidate
pool falls from 68 to 47 (−31%) between the published criterion and the
harmonised whole-blood variant.

lncRNA coverage is the structural constraint: only **984** lncRNAs are measurable
in ≥3 whole-blood cohorts and **94** across all seven, against 13,220
protein-coding genes. Expressed as retention through the cross-cohort
intersection, the asymmetry is stark: **40.7% of protein-coding genes (7,726 of
18,975) survive into the common whole-blood gene space against 1.8% of lncRNAs
(94 of 5,110)**, and none of the 8,181 unannotated features (Figure 1,
Table S2). Cross-cohort
conclusions about lncRNAs are correspondingly weaker, and most annotated lncRNAs
could not be assessed at all.

Table 4 gives the disposition of each previously proposed candidate gene
under this analysis, combining identifier resolution with the stability
assessment. **EPHA2, TPCN1, ZBED3, LAS1L,
TM9SF4 and SIGLEC17P** are all evaluable in the whole-blood meta-analysis and **not
significant** in it. **LINC02044** is not evaluable at
all: it failed expression filtering in every cohort and is measured in 0 of 7.
**ENSG00000261799** is measured in 2 of 7 whole-blood cohorts, below the
three-cohort minimum, having depended on the PBMC cohort. **H2AFY** resolves to
MACROH2A1 and is an identifier artefact.

**GABPB1-AS1 is the one previously proposed candidate that the fixed-effect
synthesis does return**, and its disposition is worth stating in full rather than summarising.
It is significant under three of four methods in the unadjusted model (padj
0.030–0.040 across 5–6 cohorts) with 100% directional concordance, and it is
significant in only **1 to 2 of 7** leave-one-out analyses, is classified
**cohort-dependent**, and is **not significant under composition adjustment**
(padj 0.15–0.21). It is reported here as an exploratory, cohort-dependent
observation. It is not replicated, independently or otherwise.

### 3.6 Signature benchmarking: no transfer between cohorts

A chance-level Hobotnica H-score on the installed implementation is **~0.501,
not 0**, so H was read only against its own matched null and only within a
cohort. Four devices are reported separately here, because they answer
different questions and only the last two are free of selection circularity.
Table 5 summarises what each one does and does not establish; the paragraphs
below give the results.

| Device | Data used | Gene selection repeated? | Evaluation held out? | Main result | Main limitation |
|---|---|---|---|---|---|
| Matched random-gene-set null | within cohort, in-sample | no | no | 180 of 180 analyses pass | selection circularity: the genes were chosen on these same samples, so passing is close to tautological |
| Selection-aware null | within cohort, in-sample | **yes**, on permuted labels | no | only **5 of 28** survive | still in-sample; Welch's t-test only, for computational reasons |
| Nested cross-validation | within cohort, train/test split | yes, train folds only | **yes** | small but non-zero: mean separation **+0.026**, concentrated in one cohort at **+0.056** | 3 of 7 cohorts eligible; 80 folds per cohort reuse the same samples, so folds are **not** independent replications |
| Cross-cohort transfer | signature from one cohort, scored on another | n/a: signature is fixed | **yes**, different cohort | no evidence of transfer: **50.8%** above null, mean separation **−0.0015** | 624 rows rest on 42 ordered pairs from 7 cohorts, so rows are **not** independent; effectively a protein-coding test, since only 94 lncRNAs survive into the common gene space |

*Matched random-gene-set null (in-sample).* All 180 in-sample analyses pass.

*Selection-aware null (in-sample).* Only **5 of 28** survive a null that
repeats the gene ranking on permuted labels. In-sample performance is therefore
not evidence of a transferable signature, and in-sample separation is predicted
by cohort size (Spearman ρ = −0.929, permutation p = 0.0067) rather than by
biology.

*Nested cross-validation (held-out, within cohort).* **This is not zero, and we
do not round it to zero.** Across 240 folds (3 eligible cohorts × 4 methods ×
4 signature lengths × 5 stratified outer folds, with gene filtering,
normalisation and scaling computed train-only) the mean held-out H is 0.5108
and the mean separation fraction **+0.026**, with 171 of 240 folds above their
own null and 85 of 240 significant after within-cohort BH. The effect is
concentrated in one cohort: GSE114192 gives **+0.056** (H 0.5194) with 59 of 80
folds significant, against +0.016 (16 of 80) for GSE181143 and +0.006 (10 of 80)
for GSE221521. Four cohorts were ineligible at minimum group sizes of 8, 5, 10
and 25 against the n ≥ 30 threshold, and were recorded as such rather than
forced into a five-fold split. Three qualifications travel with this result and
should not be separated from it: the magnitude is small (0.056 places H 5.6% of
the way from chance to perfect separation); the 80 folds within a cohort re-use
the same samples across overlapping training sets, four methods and four
lengths, so they are not exchangeable draws and no p-value is computed from
treating them as such, and **the ordering runs against a biological reading**, a shared T2D signal should be recovered better in larger cohorts, whereas the
smallest of the three shows the most and the largest shows essentially none.
The two cohorts carrying this signal are also the two with no sex or age
metadata at all, so demographic confounding cannot be excluded for them.

*Cross-cohort transfer (no circularity).* Across 624 transfers the mean
separation fraction is **−0.0015**, with **317 of 624 (50.8%)** above their own
matched null, indistinguishable from the 50% expected by chance.

**These 624 transfers are not independent observations, and we do not treat
them as such.** They comprise all **42** ordered source→target pairs among the
seven whole-blood cohorts, each evaluated across five differential-expression
methods and four signature lengths (~14.9 rows per pair); every cohort appears
in roughly 184 of the 624 rows, as both source and target. A formal test
assuming 624 exchangeable trials is therefore not valid, and we report no such
test. Collapsing to the 42 ordered pairs (the largest plausibly exchangeable
unit, and still not strictly independent because cohorts recur across pairs)
gives a mean separation fraction of **−0.0007** with **22 of 42 pairs (52.4%)**
above their own null, spanning −0.159 to +0.086. The conclusion is therefore
unchanged by the level of aggregation: there is no evidence of transfer. What
we cannot supply is a valid significance statement, and we prefer to say so
rather than quote one that assumes independence the design does not provide. Because only 94 lncRNAs survive into the common
whole-blood gene space (§3.5), this analysis is in effect a test of
protein-coding signatures; it is strong evidence that no *evaluable* signature
transfers and much weaker evidence about lncRNA signatures specifically.

### 3.7 Positive controls: the machinery works; one biological control failed

All nine sex-differential genes are recovered with the correct direction and
unanimous concordance (XIST −8.97; Y-linked +6.5 to +8.7). This validates normalisation, differential
expression, the derived standard error and pooling, and **nothing about
T2D biology** (Figure S7, Table S7).

The neutrophil-granule gene set (n = 2,916 participants in the external source [15])
shifts coherently upward in T2D (14/14, 15/15 and 13/14 by method; 0 of 2,000
random sets match), though only CAMP and MMP8 are individually significant.

**TXNIP was not recovered** (significant in 1 of 7 leave-one-out analyses;
padj 0.41). We report this as a failed positive control. Its source evidence is
PBMC rather than whole blood, a disclosed tissue mismatch, and glucose-lowering
therapy would be expected to attenuate a glucose-induced transcript; but a failed
control is a failed control, and it bounds what this pipeline demonstrably
detects.

**No positive control was available for the lncRNA question.** No consensus,
broadly replicated whole-blood lncRNA T2D signature exists to recover, so the
lncRNA arm has no demonstrated sensitivity floor at all.

### 3.8 The replication criterion has no universally optimal setting

Simulation under cohort-specific confounding, the regime these cohorts exhibit, returns a false-discovery rate of **0.58 (95% CI 0.16–0.85)** for
fixed-effect synthesis and **0.41 (0.08–0.83)** for Stouffer, while a
directional-concordance gate gives **0.14 (0.01–0.58)**, over 1,000 replicates
parameterised from the observed group sizes and standard errors. Two
qualifications belong with those numbers. **The intervals are wide and overlap
substantially**, so the ordering of the criteria is better supported than the
precise values, and a point estimate of 0.14 does **not** demonstrate control
at a nominal 5% level. And under a **complete null**, the stratum-wise variants
used in the primary analysis show a family-wise error rate of **0.216** (0.219
for Stouffer stratum) against **0.064** and **0.051** for their global
counterparts; so the stratified correction buys sensitivity at a measurable
cost in error control (Figure 4, Figure 5). But that gate
cannot declare any gene measured in fewer than six cohorts, and **75.7% of
evaluable lncRNAs (745 of 984)** sit below that threshold, a measured 3.3-fold
biotype penalty. For the lncRNA track specifically, no single replication
criterion in this family is reliable.

**The principal limitation of the lncRNA analysis is testability, not a
demonstrated biological null.** Six facts bound what this study can say about
lncRNAs, and they should be read together. Of the 984 lncRNAs measurable in at
least three whole-blood cohorts, **745 (75.7%) fall below the six-cohort
coverage the directional-concordance procedure requires before it can declare
any gene**; so for three-quarters of the evaluable lncRNA track that procedure
returns no verdict at all, by construction rather than by result. Only **94**
are measurable across all seven cohorts, against 13,220 protein-coding genes;
expressed as retention through the cross-cohort intersection, **1.8% of lncRNAs
survive against 40.7% of protein-coding genes**. **No lncRNA positive control
was available**, because no consensus, broadly replicated whole-blood lncRNA
T2D signature exists to recover, so the lncRNA arm has **no demonstrated
sensitivity floor**: we cannot state the smallest lncRNA signal this pipeline
would have detected. One lncRNA (BAIAP2-DT) is moderately stable and one
(GABPB1-AS1) is cohort-dependent; neither is independently replicated.
**A transcript that could not be evaluated is not a transcript shown to be
irrelevant**, and the absence of a replicated lncRNA signature here should not
be read as evidence that biologically relevant whole-blood lncRNA signals are
absent.

### 3.9 The neutrophil-granule enrichment is a hypothesis, not independent replication

Against the 13,220 genes actually eligible in the meta-analysis, the 60
stability-filtered protein-coding genes are enriched for neutrophil/secretory-
granule components: *specific granule lumen* (5 genes, 18.1-fold, BH
4.9×10⁻⁴) through Reactome *Neutrophil degranulation* (9 genes, 4.5-fold, BH
8.4×10⁻³; Figure 6, Table 6). Background definitions and the full
sensitivity grid are in Tables S3 and S4. The cluster survives excluding electronically inferred annotations
and is driven neither by a single gene nor by a single gene family.

Three qualifications are essential. First, it rests on **9 of the 60 genes**.
Second, two of those nine (CAMP, MMP8) are shared with our own neutrophil
positive control (external evidence and access dates in Table S8), and **removing them leaves 1 of 18 terms significant**; so
this is a second view of overlapping evidence, **not independent replication**.
Third, the background matters: against a whole-genome background the same genes
return 34 GO:BP and 16 Reactome terms instead of 4 and 1, so most of that
apparent enrichment would be an artefact of assay coverage.

None of the lncRNA candidates belongs to any surviving enrichment term.

### 3.10 Motif analysis: background-dependent and biologically unsupported

A motif scan applying no background model yields **all 90 published
rows** of the previously reported promoter association, with identical scores
and identical positions.

That procedure applies no background set, no null model, no p-value and
no multiple-testing correction, so it cannot establish over-representation. Matches of that kind are not scarce: **58–80
of the 769 motifs clear the same threshold in every promoter scanned** (7.5–10.4%
of the database), in protein-coding, lncRNA and pseudogene promoters alike. The
published table reports 90 of 640 motif–gene pairs that qualified.

With backgrounds applied, the result inverts according to which background is used: for the 60-gene
set, 44 motifs are significant against dinucleotide-shuffled DNA under the
exact Poisson-binomial null and **none against 200 real promoters**. Averaged
over those same 44 motifs the observed hit fraction is 0.403 against a
background fraction of 0.382; averaged over the whole 769-motif database it is 0.100 against 0.101 (Figure 7,
Table 7). The no-background scan is tabulated in Table S5 and the
transcription-factor expression evidence in Table S6. Across all five input sets the counts
are 44 / 0 / 13 / 0 / 1 against shuffled DNA and 0 / 0 / 0 / 1 / 1 against real
promoters; the one promoter-significant motif arises in the nine-gene granule
set, not in the primary set.
The shuffle comparison detects that a promoter is not random DNA: true, and not
a statement about these genes. The NR1H4 model highlighted previously occurs in
**72.5%** of background promoters; the VDR model in 73.0%.

Two further findings remove the regulatory interpretation. PPARA, NR1H4, VDR and
RORG fall in a **single PWM-similarity cluster** (7 models, 4 factors,
correlation ≥0.80) sharing the nuclear-receptor half-site, one binding
preference, not three independent factors. And two of the four implicated
factors are effectively absent from the tissue: **NR1H4 (FXR) 0.00 TPM and PPARA
0.71 TPM in GTEx whole blood, both ranking last of 54 tissues** [17,32] (NR1H4 is 39.1
TPM in liver). VDR (7.3 TPM) and HIF1A (63.3 TPM) are expressed in blood; even
for those, a motif match remains a sequence observation.

### 3.11 Literature panels

Twelve blood insulin-resistance signature genes were tested: S100A8,
S100A9, TXNIP, IL1B, NLRP3 and CCL2 (stress) and IRS1, PPARGC1A, ADIPOR1,
IL10, FOXO1 and TFAM (protective). **Three of them (CCL2, IL10, PPARGC1A) are
not evaluable in whole blood at all**, falling below the three-cohort minimum
once the PBMC cohort is removed. Of the nine that are evaluable, **one reaches
nominal significance** under the published criterion (S100A8,
p = 0.045) with ADIPOR1 borderline at p = 0.054. **None approaches FDR
significance**: the lowest adjusted p in the panel is 0.660. Of Tkachenko et
al.'s [1] five consistent genes, four are evaluable (SHANK1 is not) and only
TPCN1 reaches nominal significance, at p = 0.0071, padj = 0.483.

All figures in this subsection are from the whole-blood analysis under
the published criterion. No gene in either panel reaches FDR significance under
that criterion, and none does under the more sensitive fixed-effect synthesis
either, whose lowest adjusted p across the two panels is 0.052 (PC).

> **[AUTHOR QUERY: AD-01 / AD-08].** This twelve-gene set requires an
> attribution and a citation. It has been described as "an established
> literature biomarker gene set", but the acronym used for it is nowhere
> expanded and no citation is given; a separate internal description instead
> attributes it to the authors' own earlier work, which is a different claim.
> The gene list itself is fully specified in the analysis code and the
> statistical result above is unaffected by how the set is attributed, so
> the genes are named directly here. **The authors must either supply the
> expansion and citation, or confirm the correct attribution.** This text must
> not be finalised while the attribution is unresolved.

Two of the three Wang et al. panel transcripts were traced to annotated loci
(CHCHD2, GRINA); neither showed cross-study signal. The third, MSTRG.90147.1, is
a study-specific StringTie assembly identifier with no equivalent in any
GENCODE-annotated public dataset, and cannot be evaluated externally without
re-running that study's own assembly pipeline on its own reads.

---

---

## 4. Discussion

**The negative result is robust.** Under the published criterion no gene
reaches FDR significance, before or after identifier harmonisation, with or
without the PBMC cohort, and in every variant of the criterion tested. The
p-value distribution shows no global inflation (λ = 1.08). And study-specific
assembly identifiers cannot be externally validated, an observation that
generalises beyond this dataset.

**Replication criteria are not interchangeable, and the differences are
measurable.** This is the finding with the widest application. Applying
Benjamini–Hochberg within coverage stratum, a reasonable-looking choice that
buys sensitivity, raises the family-wise error rate roughly fourfold relative
to the global variant under a complete null (0.216 against 0.064 for fixed
effect; 0.219 against 0.051 for Stouffer). Under cohort-specific confounding,
every criterion we tested except the directional-concordance gate loses
false-discovery control. The concordance gate's own point estimate of 0.14
carries a 95% confidence interval of 0.011–0.579 and therefore does **not**
demonstrate control at a nominal 5% level; and it cannot declare any gene
measured in fewer than six cohorts, which excludes 75.7% of evaluable lncRNAs.
There is no universally optimal setting in this family, and a study that does
not state which trade-off it has taken has not specified its method.

**Calibration is not false-discovery control.** The λ = 1.08 statistic shows
no global p-value inflation. It is silent about whether discoveries survive
cohort-specific confounding, and the simulation shows they often do not. These
are three distinct properties (genomic inflation, false-discovery control
under confounding, and complete-null family-wise error) and reporting one does
not license a claim about another.

**Annotation coverage is a first-order effect, not a footnote.** Only 1.8% of
lncRNAs survive the cross-cohort intersection against 40.7% of protein-coding
genes; 984 lncRNAs are measurable in at least three whole-blood cohorts and 94
in all seven, against 13,220 protein-coding genes. A pipeline that applies the
same coverage requirement to both biotypes is not applying the same test to
both biotypes.

**Identifier handling is scientific, not clerical.** Harmonising identifiers
changed the candidate list, and two genes that rank among the highest before
harmonisation prove to
be identifier artefacts rather than biology (§3.5, Table 4). Any cross-study
analysis that spans platform generations inherits this problem.

**Cohort dominance.** With cohorts ranging from 130 samples to 10, one cohort
can determine the result: removing GSE221521 multiplies discoveries tenfold and
replaces ~90% of the list. Any cross-study design on public data should report
this explicitly rather than presenting a pooled list as if each cohort
contributed comparably.

**How much may be cell composition.** Most of it. Adjustment removes 75–98% of
within-cohort signal and leaves eight stable protein-coding genes. We cannot distinguish altered transcription within a cell type from an
altered mixture of cell types. This is not resolved here;
it is measured and disclosed. Resolving it requires measured cell counts, or
sorted-cell or single-cell data.

**What the null licenses.** Not "no effect". At 4.8% power for a 1.20-fold
change, the analysis is close to blind to small effects; above about 1.6-fold it
is genuinely constraining. The honest statement is that no *large*, consistent,
cross-cohort whole-blood signal exists in these data at these sample sizes.

**Why the lncRNA evidence is weakest.** Not because lncRNAs were tested and
found null, but because most of them could not be tested at all. The coverage
and sensitivity constraints are set out together in §3.8: cohort coverage
leaves three-quarters of the evaluable lncRNA track outside the reach of the
directional-replication rule, and no lncRNA positive control exists to
establish what signal the pipeline would have detected. The one moderately
stable lncRNA has no functional study in any tissue. The lncRNA question is
therefore closer to unanswered than to answered negatively, and we report it as
such rather than as a negative finding.

**The neutrophil-granule observation remains a hypothesis, not independent
replication.** The one coherent biological theme is neutrophil granule content,
and it agrees with the strongest whole-blood T2D association reported by a
2,916-participant external study. We deliberately do not call this replication:
our set shares two genes with the positive control that supplies that external
evidence, and removing them leaves one term significant. It is also precisely
what differing neutrophil fractions between cases and controls would produce, the confounder §3.4 shows to be dominant. It merits a properly designed test.

**Why motif occurrence proved uninformative.** A short motif matches a 2.2 kb
promoter readily; 7.5–10.4% of an entire motif database does so in every
promoter we scanned. Without a background, "the promoter contains motif X" is
near-certain for many X. With a background of real promoters, nothing in our
gene set stands out. And a motif for a transcription factor that is not
expressed in blood cannot support a regulatory claim about blood.

**What would be required.** For a whole-blood T2D biomarker: cohorts large
enough for the effect sizes actually in play (≥1.2-fold requires substantially
more than 74 vs 50 per cohort at genome-wide thresholds); measured cell
composition; prespecified criteria benchmarked for false-discovery behaviour
under realistic heterogeneity; and validation in cohorts not used for selection.
For cell-intrinsic or mechanistic lncRNA claims: sorted-cell or single-cell
data, transcript-level quantification in more than one cohort, and direct
functional evidence (ChIP-seq, ATAC-seq or reporter assays) rather than
sequence-level motif matches. For cross-study reanalysis generally: report the
criterion's benchmarked error behaviour, report per-biotype coverage, and report
what the result does under leave-one-cohort-out.

---

### 4.1 Limitations

1. **Cell composition is not resolved**, only measured. It removes 75–98% of
   within-cohort signal and is the dominant alternative explanation for every
   expression result here.
2. **Power is low for small effects** (0.048 at 1.20-fold). Absence of
   significance is not evidence of absence.
3. **lncRNA coverage is severely restricted** (984 of ~18,900 evaluable at k≥3).
4. **No lncRNA positive control exists**, so the lncRNA arm has no demonstrated
   sensitivity.
5. **One biological positive control failed** (TXNIP), bounding what the
   pipeline is shown to detect.
6. **The granule enrichment is not independent** of our own positive control.
7. **Motif analysis is sequence-level only** and shows no enrichment against
   real promoters.
8. **No formal cross-platform batch correction** in the primary analysis, by
   design; a ComBat-seq comparison is reported separately.
9. **Binary case–control design**: clinical severity metadata (HbA1c, duration,
   treatment) are unavailable for most cohorts.
10. **GSE184050's tissue is ambiguous** ("peripheral blood"); its removal is
    reported for every primary result.
11. **Transcript-level resolution exists in only one cohort**, limiting the
    Wang et al. panel assessment.
12. **Deconvolution used xCell, not CIBERSORTx**, which was unavailable; scores
    are enrichment scores, not absolute fractions.
13. **Six of nine promoter sequences were not archived** by the run that first
    produced them and were re-fetched; the serving Ensembl release is
    unrecoverable.
14. **Per-cohort exclusions were not independently verified** against each source
    study's own quality control.
15. **Nested cross-validation was possible in only three cohorts** (n ≥ 30 per
    group), and the small held-out effect it found is concentrated in the
    smallest of those three, the opposite of the ordering a shared signal
    would produce, in two cohorts that have no sex or age metadata.

---

---

## 5. Conclusions

A replication-focused reanalysis of seven public whole-blood T2D cohorts (456
samples) finds no gene, coding or non-coding, with a genome-wide significant,
consistently reproducible signal under the published criterion, in a test
showing no global p-value inflation (λ = 1.08), which, as the simulation in
§3.8 shows, is not the same as demonstrated false-discovery control under
cohort-specific confounding. A more sensitive synthesis does return significant
genes, but none of them met the stringent highly stable criterion under
leave-one-cohort-out assessment, and the moderately stable subset, 60
protein-coding genes and one lncRNA, is not independently replicated.

These analyses do not establish a robust, independently replicated lncRNA
biomarker signature for T2D in whole blood. Apparent signals are sensitive to
cohort composition, analytical method, cellular composition, identifier coverage
and validation design, and we quantify each of those sensitivities. A qualified
neutrophil/secretory-granule enrichment remains, but it is not independent of
our positive-control evidence and establishes no regulatory mechanism. The
promoter-motif interpretation reported in the prior meta-analysis is not
supported once an appropriate background is used.

The transferable result is the characterisation itself. The replication criteria
in common use for multi-cohort expression synthesis differ measurably in
false-discovery and family-wise error behaviour, those differences are
reproducible in simulation, and per-biotype annotation coverage determines which
genes a criterion can speak about at all. Larger and better-characterised
cohorts, with measured cell composition, prespecified and benchmarked
replication criteria, and validation independent of selection, are required
before a whole-blood lncRNA biomarker claim for T2D can be evaluated at all.

---

## Statements

**Ethics.** Secondary analysis of publicly available de-identified human gene
expression data from NCBI GEO (accessions in Table 1). Ethical approval and
participant consent were obtained by the original studies. No additional
institutional review was required.

**Data availability.** All primary data analysed here are public and were not
redistributed: the eight source series are available from NCBI GEO under the
accessions listed in Table 1. Derived outputs underlying every figure and
table (per-cohort differential-expression results, meta-analysis tables,
deconvolution output, stability and signature assessments, enrichment and motif analyses) are provided as supplementary files and are deposited in the
project repository cited below.

**Code availability and open-source statement.** A public repository
(https://github.com/usamamanzoor1121-pixel/t2d-blood-lncrna, MIT licence)
holds the Nextflow-orchestrated reference-preparation and cohort-assembly code
with pinned dependency versions. The remaining analysis code for this study is
released under the same licence in that repository, with promoter sequences
committed so the motif step runs offline without network access. No closed-source or
bespoke binary component is required to reproduce any result reported here; the
analysis uses published, openly available tools throughout.

> **[AUTHOR ACTION REQUIRED BEFORE SUBMISSION; AD-07-adjacent].** NAR Genomics
> and Bioinformatics "requires all authors, where ethically possible, to publicly
> release all data and software code underlying any published paper **as a
> condition of publication**", and operates a strict open-source policy. The
> analysis code and derived outputs for this study are not yet in the
> public repository.
> The two paragraphs above are written as they will read once that release has
> happened and **must not be submitted before it has**. This is an outstanding
> author decision, not an editorial detail.

**AI use disclosure.** *(The authors have elected to use the target journal's
required form of words; the text below stands in until that policy is confirmed
against NAR Genomics and Bioinformatics' current instructions and is **not**
presented as the final disclosure.)* AI assistance was used for code
implementation, analysis scripting, documentation and manuscript drafting under
author direction. All scientific decisions, interpretation, verification of
citations and final approval are the authors'. AI tools did not perform
scientific validation and did not independently verify biological conclusions.
Every analysis script is accompanied by tests with documented expected outputs.

**Author contributions.** Usama Manzoor designed the analysis pipeline.
Ayesha Khalid contributed to manuscript preparation. Haseeb Raza and Usama
Manzoor contributed to writing the analysis scripts. Yulia A. Medvedeva
supervised the research.

> **[AUTHOR QUERY: AD-02].** Two items in this statement are unresolved and
> are not resolved here. First, **Haseeb Raza is named as a contributor but is
> not in the author list of record** (Usama Manzoor, Ayesha
> Khalid, Yulia A. Medvedeva) and no affiliation was supplied; whether he
> should be added as an author or named in the Acknowledgements is an
> authorship decision the authors must make. Second, NAR Genomics and
> Bioinformatics requires an Author Contributions statement, and whether to
> express it in CRediT taxonomy terms was marked "unsure" by the authors, so
> the statement is given in prose. Please confirm it.

**Acknowledgements.** *(To be completed by the authors. NAR Genomics and
Bioinformatics requires an Acknowledgements section.)*

**Funding.** *(To be supplied by the authors.)*

**Conflicts of interest.** *(To be supplied by the authors.)*

---

## Figure legends

**Figure 1. Cohort coverage is biotype-dependent.** Number of genes (left,
log scale) and percentage of each biotype track retained (right) as a function
of the number of whole-blood cohorts in which a gene is measured, for the seven
whole-blood cohorts (456 samples). Biotypes are assigned from GENCODE v44.
Descriptive; no statistical test is applied. lncRNAs fall away fastest as the
coverage requirement rises: 1.8% of lncRNAs survive into the gene space common
to all seven cohorts against 40.7% of protein-coding genes. Source:
`results/revised/meta_analysis/gene_cohort_coverage.csv.gz`.

**Figure 2. The published criterion returns no significant gene in any of its
four variants.** Genes passing the manuscript's own candidate threshold
(uncorrected p < 0.001) under each variant of the published
Stouffer-with-concordance criterion (left), and the composition of that
candidate pool by cohort coverage and concordance (right). Seven whole-blood
cohorts; Benjamini–Hochberg applied within coverage stratum; significance
assessed at padj < 0.05. Confirmatory. No gene reaches padj < 0.05 in any
variant (0 of 15,096 evaluable genes). Source:
`results/revised/meta_analysis/criterion_variant_summary.csv`.

**Figure 3. Removing one cohort reorders the results and changes the candidate
list.** Left: rank reordering of the discovery list when each of the seven
whole-blood cohorts is removed in turn. Right: the number of leave-one-out
analyses in which each gene remains significant, coloured by its pre-specified
stability class: *highly stable* (significant in the full analysis and all
seven leave-one-out analyses, no sign change, pooled effect within ±25%),
*moderately stable* (≥5 of 7, no sign change), *cohort-dependent* (<5 of 7, or
any sign change). Unadjusted model, fixed-effect synthesis with
Benjamini–Hochberg within coverage stratum. Counts are **gene–method rows**,
not distinct genes (see the note to Table 3). Confirmatory. No gene reaches the
highly stable class. Source:
`results/revised/stage7/stability_classification.csv.gz`.

**Figure 4. Simulated sensitivity by true effect size, and false positives
under the complete null.** Left: sensitivity of each replication criterion as a
function of the simulated true effect size, with bars giving 95% Monte-Carlo
intervals. Right: family-wise error rate under a **complete null** (no true
effects), showing that applying Benjamini–Hochberg within coverage stratum
raises the family-wise error rate roughly fourfold relative to the global
variant (0.216 against 0.064 for fixed effect; 0.219 against 0.051 for
Stouffer). Simulation over **1,000 replicates**, parameterised from the
observed per-cohort group sizes and standard-error distributions. Simulated,
not empirical: these are properties of the criteria under a known truth, not
findings about T2D. Source:
`results/revised/stage7/simulation_performance.csv`.

**Figure 5. False-discovery rate and the sensitivity trade-off under
cohort-specific confounding.** Left: empirical false-discovery rate of each
criterion under a clean shared-effect scenario and under cohort-specific
confounding, with the nominal 0.05 level marked; under confounding every
criterion except the directional-concordance gate loses false-discovery
control. Right: false-discovery rate against sensitivity under confounding,
showing the trade-off each criterion makes. Same 1,000-replicate simulation as
Figure 4. The point estimates carry wide, overlapping 95% confidence intervals
(fixed effect 0.161–0.852; Stouffer 0.082–0.834; concordance gate 0.011–0.579),
so the ordering of the criteria is better supported than the values, and the
concordance gate's 0.14 point estimate does **not** demonstrate control at a
nominal 5% level. Simulated. Source: as Figure 4.

**Figure 6. Enrichment of the 60-gene stability-filtered set against the
eligible-gene background.** Every term reaching significance for the 60
distinct moderately stable protein-coding genes, plotted by enrichment ratio
(observed overlap fraction divided by background fraction, (k/n)/(K/N)).
One-sided hypergeometric test against the **13,220 protein-coding genes
actually evaluable in the meta-analysis**, not a whole-genome background;
Benjamini–Hochberg applied within declared term families; significance at
BH < 0.05. Exploratory. The enrichment rests on 9 of the 60 genes, two of which
(CAMP, MMP8) are shared with this study's own neutrophil positive control; it
is not independent replication (§3.9). Sources:
`results/revised/stage8/table_03_go_bp.csv`,
`results/revised/stage8/table_05_go_cc.csv`.

**Figure 7. Motif significance inverts according to the background used.**
Number of HOCOMOCO v11 motifs surviving correction (of 769 tested) for each
input gene set, under two different backgrounds: dinucleotide-preserving
shuffles of the same promoters, and 200 real promoters of whole-blood-expressed
genes. Benjamini–Hochberg across all 769 motifs within each gene set and
background; significance at BH < 0.05. **The two backgrounds answer different
questions and are not interchangeable.** For the 60-gene set, 44 motifs are
significant against shuffled DNA and **none** against real promoters: the
shuffle comparison detects that a promoter is not random DNA, which is true of
any promoter and is not a statement about these genes. Confirmatory and negative. Source:
`results/revised/stage9/motif_enrichment_results.tsv`.

---

---

## Table notes

**Note to Table 3 (stability classification).** The table is indexed by
**gene–method row**, not by gene: a gene qualifying under several
differential-expression methods contributes one row per method. In the
unadjusted model the moderately stable protein-coding class comprises **82
gene–method rows spanning 60 distinct genes**. **Three of the 60** qualify under
all four methods, one under three, 11 under two and **45 under exactly one**.
The composition-adjusted model is classified separately and is reported in
§3.4; it contains eight distinct moderately stable protein-coding genes and no
lncRNA. Stability classes are defined in §3.3 and were fixed before any
leave-one-out result was computed.

---

## References

1. Tkachenko AA, Tonyan ZN, Nasykhova YA, Barbitoff YA, Renev IN, Danilova MM, et al. Cross-Study Meta-Analysis of blood transcriptomes in type 2 diabetes. International Journal of Molecular Sciences. 2025;26(24):12046.

2. Wang Y, Qu Y, Dong M, Zhang Y, Zhao N, Song S, et al. Integrated transcriptome and single-cell sequencing analysis identify blood-pancreas shared lncRNA biomarkers in new-onset T2DM. PLoS One. 2026;21(3):e0345359.

3. Clough E, Barrett T, Wilhite SE, Ledoux P, Evangelista C, Kim IF, et al. NCBI GEO: archive for gene expression and epigenomics data sets: 23-year update. Nucleic Acids Research. 2024;52(D1):D138-D144.

4. Xiang Z-Y, Chen S-L, Qin X-R, Lin S-L, Xu Y, Lu L-N, et al. Changes and related factors of blood CCN1 levels in diabetic patients. Frontiers in Endocrinology. 2023;14:1131993.

5. Zhu H, Chen Y-m, Gong W-k, Lai J-b, Yao B-b, Zhao Z-j, et al. Shared and specific biological signalling pathways for diabetic retinopathy, peripheral neuropathy and nephropathy by high-throughput sequencing analysis. Diabetes and Vascular Disease Research. 2022;19(4):14791641221122918.

6. Chen H-H, Petty LE, North KE, McCormick JB, Fisher-Hoch SP, Gamazon ER, et al. Novel diabetes gene discovery through comprehensive characterization and integrative analysis of longitudinal gene expression changes. Human Molecular Genetics. 2022;31(18):3191-3205.

7. Queiroz AT, Vinhaes CL, Fukutani ER, Gupte AN, Kumar NP, Fukutani KF, et al. A multi-center, prospective cohort study of whole blood gene expression in the tuberculosis-diabetes interaction. Scientific Reports. 2023;13(1):7769.

8. Eckold C, Kumar V, Weiner J, Alisjahbana B, Riza A-L, Ronacher K, et al. Impact of intermediate hyperglycemia and diabetes on immune dysfunction in tuberculosis. Clinical Infectious Diseases. 2021;72(1):69-78.

9. Anders S, Huber W. Differential expression analysis for sequence count data. Genome Biology. 2010;11(10):R106. doi:10.1186/gb-2010-11-10-r106.

10. Welch BL. The generalization of 'Student's' problem when several different population variances are involved. Biometrika. 1947;34(1-2):28-35.

11. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. Journal of the Royal Statistical Society: Series B (Methodological). 1995;57(1):289-300.

12. Frankish A, Carbonell-Sala S, Diekhans M, Jungreis I, Loveland JE, Mudge JM, et al. GENCODE: reference annotation for the human and mouse genomes in 2023. Nucleic Acids Research. 2023;51(D1):D942-D949.

13. Yates A, Beal K, Keenan S, McLaren W, Pignatelli M, Ritchie GR, et al. The Ensembl REST API: Ensembl data for any language. Bioinformatics. 2015;31(1):143-145.

14. Kulakovskiy IV, Vorontsov IE, Yevshin IS, Sharipov RN, Fedorova AD, Rumynskiy EI, et al. HOCOMOCO: towards a complete collection of transcription factor binding models for human and mouse via large-scale ChIP-Seq analysis. Nucleic Acids Research. 2018;46(D1):D252-D259.

15. Gudmundsdottir V, Pedersen HK, Mazzoni G, Allin KH, Artati A, Beulens JW, Banasik K, Brorsson C, Cederberg H, Chabanova E, De Masi F, Elders PJ, Forgie I, Giordano GN, Grallert H, Gupta R, Haid M, Hansen T, Hansen TH, Hattersley AT, Heggie A, Hong MG, Jones AG, Koivula R, Kokkola T, Laakso M, Løngreen P, Mahajan A, Mari A, McDonald TJ, McEvoy D, Musholt PB, Pavo I, Prehn C, Ruetten H, Ridderstråle M, Rutters F, Sharma S, Slieker RC, Syed A, Tajes JF, Thomas CE, Thomsen HS, Vangipurapu J, Vestergaard H, Viñuela A, Wesolowska-Andersen A, Walker M, Adamski J, Schwenk JM, McCarthy MI, Pearson E, Dermitzakis E, Franks PW, Pedersen O, Brunak S. Whole blood co-expression modules associate with metabolic traits and type 2 diabetes: an IMI-DIRECT study. Genome medicine. 2020;12(1):109. doi:10.1186/s13073-020-00806-6.

16. Szpigel A, Hainault I, Carlier A, Venteclef N, Batto AF, Hajduch E, Bernard C, Ktorza A, Gautier JF, Ferré P, Bourron O, Foufelle F. Lipid environment induces ER stress, TXNIP expression and inflammation in immune cells of individuals with type 2 diabetes. Diabetologia. 2018;61(2):399-412. doi:10.1007/s00125-017-4462-5.

17. GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. Science (New York, N.Y.). 2020;369(6509):1318-1330. doi:10.1126/science.aaz1776.

18. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome biology. 2014;15(12):550. doi:10.1186/s13059-014-0550-8.

19. Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics (Oxford, England). 2010;26(1):139-140. doi:10.1093/bioinformatics/btp616.

20. Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic acids research. 2015;43(7):e47. doi:10.1093/nar/gkv007.

21. Aran D, Hu Z, Butte AJ. xCell: digitally portraying the tissue cellular heterogeneity landscape. Genome biology. 2017;18(1):220. doi:10.1186/s13059-017-1349-1.

22. Zhang Y, Parmigiani G, Johnson WE. ComBat-seq: batch effect adjustment for RNA-seq count data. NAR genomics and bioinformatics. 2020;2(3):lqaa078. doi:10.1093/nargab/lqaa078.

23. Stupnikov A, Sizykh A, Budkina A, Favorov A, Afsari B, Wheelan S, Marchionni L, Medvedeva Y. Hobotnica: exploring molecular signature quality. F1000Research. 2021;10:1260. doi:10.12688/f1000research.74846.2.

24. Ashburner M, Ball CA, Blake JA, Botstein D, Butler H, Cherry JM, Davis AP, Dolinski K, Dwight SS, Eppig JT, Harris MA, Hill DP, Issel-Tarver L, Kasarskis A, Lewis S, Matese JC, Richardson JE, Ringwald M, Rubin GM, Sherlock G. Gene ontology: tool for the unification of biology. The Gene Ontology Consortium. Nature genetics. 2000;25(1):25-29. doi:10.1038/75556.

25. Huntley RP, Sawford T, Mutowo-Meullenet P, Shypitsyna A, Bonilla C, Martin MJ, O'Donovan C. The GOA database: gene Ontology annotation updates for 2015. Nucleic acids research. 2015;43(Database issue):D1057-63. doi:10.1093/nar/gku1113.

26. Kanehisa M, Furumichi M, Sato Y, Kawashima M, Ishiguro-Watanabe M. KEGG for taxonomy-based analysis of pathways and genomes. Nucleic acids research. 2023;51(D1):D587-D592. doi:10.1093/nar/gkac963.

27. Milacic M, Beavers D, Conley P, Gong C, Gillespie M, Griss J, Haw R, Jassal B, Matthews L, May B, Petryszak R, Ragueneau E, Rothfels K, Sevilla C, Shamovsky V, Stephan R, Tiwari K, Varusai T, Weiser J, Wright A, Wu G, Stein L, Hermjakob H, D'Eustachio P. The Reactome Pathway Knowledgebase 2024. Nucleic acids research. 2024;52(D1):D672-D678. doi:10.1093/nar/gkad1025.

28. Seal RL, Braschi B, Gray K, McClay J, Tweedie S, Bruford EA. Genenames.org: the HGNC and PGNC resources in 2026. Nucleic acids research. 2026;54(D1):D1098-D1107. doi:10.1093/nar/gkaf1229.

29. Altschul SF, Erickson BW. Significance of nucleotide sequence alignments: a method for random sequence permutation that preserves dinucleotide and codon usage. Molecular biology and evolution. 1985;2(6):526-538. doi:10.1093/oxfordjournals.molbev.a040370.

30. NCBI Gene Expression Omnibus. GSE154881. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154881 (no associated peer-reviewed publication identified in the GEO record; cited by accession. Accessed September 2026.)

31. NCBI Gene Expression Omnibus. GSE153315. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153315 (no associated peer-reviewed publication identified in the GEO record; cited by accession. Accessed September 2026.)

32. GTEx Portal, GTEx Analysis V8 (datasetId gtex_v8), median gene-level TPM by tissue. https://gtexportal.org/ (accessed November 2026; retrieval manifest: results/revised/stage9/tf_evidence_fetch_manifest.csv)

*Author lists, titles, journals, years and pagination were verified
against Europe PMC records; entries identified by accession or portal version
carry an access date.*
