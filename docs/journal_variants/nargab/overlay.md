<!--
Journal-specific overlay: NAR Genomics and Bioinformatics.

Only the framing sections live here. Methods, Results, Limitations, figure
legends, table notes and references are carried through VERBATIM from
docs/manuscript_revised.md by scripts/manuscript/build_journal_manuscripts.py,
so no number and no limitation can differ between variants. The build then
re-runs the full numerical gate against this variant to prove it.

Adaptation rationale: NARGAB's scope states that "Biological results may be
supported by novel experimental or by the computational re-analysis of public
datasets" and that "Reproducibility is a strong focus of the journal". The
framing therefore leads with the reproducibility and criterion-benchmarking
contribution, which is the component with real precedent in this journal, and
treats T2D whole blood as the testbed rather than as the subject. Nothing is
added to the evidence and no conclusion is strengthened.
-->

## TITLE

Cohort, method and annotation sensitivity of cross-study transcriptomic
replication: a reproducibility assessment in seven public whole-blood type 2
diabetes cohorts

## RUNNING

Reproducibility of cross-study whole-blood transcriptomic replication

## ABSTRACT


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

## KEYWORDS

reproducibility; cross-study transcriptomics; replication criteria;
false-discovery control; public data reanalysis; long non-coding RNA;
cell-composition confounding; type 2 diabetes

## INTRODUCTION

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

## DISCUSSION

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

## CONCLUSIONS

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

## STATEMENTS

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
