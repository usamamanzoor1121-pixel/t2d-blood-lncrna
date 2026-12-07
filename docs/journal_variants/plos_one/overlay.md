<!--
Journal-specific overlay: PLOS ONE.

Only the framing sections live here. Methods, Results, Limitations, figure
legends, table notes and references are carried through VERBATIM from
docs/manuscript_revised.md by scripts/manuscript/build_journal_manuscripts.py,
so no number and no limitation can differ between variants. The build then
re-runs the full numerical gate against this variant to prove it.

Adaptation rationale and the verified constraints it answers:
  * Full title no more than 250 characters, sentence case, "specific,
    descriptive, concise, and comprehensible to readers outside the field".
  * Short title no more than 100 characters.
  * Abstract no more than 300 words, non-structured, no citations.
  * Section order Title page, Abstract, Introduction, Materials and Methods,
    Results, Discussion, Conclusions (optional) - Methods come BEFORE Results,
    the opposite of Scientific Reports, which the builder handles. Conclusions
    are retained because PLOS ONE permits them.
  * Data availability statement is mandatory, with accession numbers.
  * PLOS ONE's criteria state "we consider negative and null results", and
    impact and novelty are not among them - so the framing does not have to
    claim novelty, and does not.
  * PLOS ONE's replication clause requires work that replicates or closely
    resembles prior work to carry "a sound scientific rationale" and to
    "clearly reference and discuss the existing literature". The Introduction
    therefore states the rationale for the reanalysis explicitly and up front,
    in its own paragraph, rather than leaving it implicit.
No conclusion is strengthened and no limitation is softened.
-->

## TITLE

Reproducibility of whole-blood transcriptomic signals in type 2 diabetes: a
seven-cohort reanalysis of public data quantifying cohort, method,
cell-composition and annotation sensitivity

## RUNNING

Reproducibility of whole-blood transcriptomic signals in type 2 diabetes

## ABSTRACT


Whole blood is accessible and carries immune signal implicated in type 2
diabetes (T2D), making it attractive for biomarker discovery, but individual
studies are small and agree poorly, and whether long non-coding RNAs (lncRNAs)
carry a reproducible whole-blood T2D signal has not been assessed at
comparable scale. We reanalysed eight public GEO series, using seven
whole-blood cohorts (456 samples; 239 T2D, 217 control) as the primary
analysis and re-deriving every per-cohort estimate from primary expression
matrices rather than pooling published results. We then varied, one factor at
a time, the differential-expression method, the replication criterion, the
inclusion of each cohort, the handling of gene identifiers, and adjustment for
blood-cell composition. No gene reached genome-wide significance under the
published Stouffer-with-concordance criterion in any of its four variants (0
of 15,096 evaluable genes), in a test showing no global p-value inflation. A
more sensitive fixed-effect synthesis did return significant genes, yet no
gene in any track met the stringent *highly stable* criterion (significant in
the full analysis and in all seven leave-one-out analyses, with the effect
within ±25%), although **60 distinct protein-coding genes and one lncRNA
(BAIAP2-DT)** met the weaker *moderately stable* criterion (≥5 of 7); and
removing the single most influential cohort multiplied discoveries tenfold
while replacing about 90% of the list. A 1,000-replicate simulation showed
that applying false-discovery correction within coverage stratum raises the
family-wise error rate roughly fourfold under a complete null, and that under
cohort-specific confounding only a directional-concordance gate retained
control, a gate that cannot declare genes measured in fewer than six cohorts,
excluding most evaluable lncRNAs. Cell-composition adjustment removed 75–98%
of within-cohort signal. Two genes ranked highest before harmonisation were identifier
artefacts. The lncRNA conclusion is limited by testability rather than by a
demonstrated biological null. We report these sensitivities rather than a
biomarker.

## KEYWORDS

type 2 diabetes; whole-blood transcriptome; long non-coding RNA;
reproducibility; public data reanalysis; replication criteria;
cell-composition confounding

## INTRODUCTION

Type 2 diabetes mellitus (T2D) involves systemic changes in energy handling and
immune function, much of which is visible in circulating blood cells. Whole
blood is therefore an attractive biomarker tissue: it avoids invasive sampling
and captures the monocyte, inflammasome and neutrophil biology implicated in
disease pathogenesis. In practice, individual whole-blood T2D expression studies
are small, use heterogeneous platforms, and frequently disagree about which
genes change.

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
and 85+85 subjects, supported by pancreatic single-cell data [2].

**Rationale for this reanalysis, and how it differs from the prior work.** This
study overlaps in data with the eight-cohort meta-analysis described above, and
we state plainly why a reanalysis was necessary rather than assuming it. Three
reasons. First, **biotype coverage**: the prior analysis was restricted to
protein-coding genes, so the question of whether lncRNAs carry a comparable
reproducible signal was not addressed, and lncRNA annotation is sparse enough
that it cannot be assumed to behave like the coding track. Second, **criterion
characterisation**: the replication criterion used to declare genes
reproducible had not been benchmarked for false-discovery or family-wise error
behaviour, so it was not known which of its variants should be trusted, or
under what heterogeneity. Third, **sensitivity measurement**: the dependence of
the reported gene lists on cohort inclusion, differential-expression method,
gene-identifier vintage and blood-cell composition had not been quantified, and
each of these can move a gene list substantially. We therefore re-derive every
per-cohort estimate from primary expression data rather than pooling published
effect estimates, and we report what changes when each analytical choice
changes. The result is partly confirmatory of the prior null and partly a
correction of interpretations built on top of it; both are reported.

Concretely, we ask three questions. First, whether extending a
replication-focused cross-study analysis to the full lncRNA biotype reveals
signal comparable to that reported for protein-coding genes. Second, whether the
recently proposed small-cohort lncRNA panel shows any cross-cohort support in
independent public data. Third, and this paper's main contribution, **how much
of any apparent answer survives changing the analytical choices.**

## DISCUSSION

**The negative result is robust.** Under the published criterion no gene
reaches FDR significance, before or after identifier harmonisation, with or
without the PBMC cohort, and in every variant of the criterion tested. The
p-value distribution shows no global inflation (λ = 1.08). And study-specific
assembly identifiers cannot be externally validated, an observation that
generalises beyond this dataset.

**Where the apparent signal comes from.** Three findings bear on this.
Harmonising identifiers changes the candidate list, and two genes that rank
highly before harmonisation prove to be identifier artefacts rather than
biology, which is why symbol vintage is a
scientific and not a clerical matter in cross-study work (§3.5, Table 4). The
regulatory interpretation built on promoter motifs does not survive comparison
with real promoters. And the candidate list's implicit stability does not
survive leave-one-cohort-out analysis.

**Replication criteria are not interchangeable, and calibration is not
false-discovery control.** Applying Benjamini–Hochberg within coverage stratum
raises the family-wise error rate roughly fourfold relative to the global
variant under a complete null (0.216 against 0.064 for fixed effect; 0.219
against 0.051 for Stouffer). Under cohort-specific confounding, every criterion
we tested except the directional-concordance gate loses false-discovery control,
and that gate's own point estimate of 0.14 carries a 95% confidence interval
of 0.011–0.579, so it does **not** demonstrate control at a nominal 5% level,
and it cannot declare any gene measured in fewer than six cohorts, which
excludes 75.7% of evaluable lncRNAs. Separately, λ = 1.08 shows no global
p-value inflation but is silent about whether discoveries survive
cohort-specific confounding. Genomic inflation, false-discovery control under
confounding, and complete-null family-wise error are three distinct properties,
and reporting one does not license a claim about another.

**How much may be cell composition.** Most of it. Adjustment removes 75–98% of
within-cohort signal and leaves eight stable protein-coding genes. We cannot distinguish altered transcription within a cell type from an
altered mixture of cell types. This is not resolved here;
it is measured and disclosed. Resolving it requires measured cell counts, or
sorted-cell or single-cell data.

**Cohort dominance.** With cohorts ranging from 130 samples to 10, one cohort
can determine the result: removing GSE221521 multiplies discoveries tenfold and
replaces ~90% of the list. Any cross-study design on public T2D blood data
should report this explicitly rather than presenting a pooled list as if each
cohort contributed comparably.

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
sequence-level motif matches.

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

Larger and better-characterised cohorts, with measured cell composition,
prespecified and benchmarked replication criteria, and validation independent of
selection, are required before a whole-blood lncRNA biomarker claim for T2D can
be evaluated at all.

## STATEMENTS

**Data availability.** All primary data analysed in this study are third-party
data, publicly available without restriction from the NCBI Gene Expression
Omnibus under the accession numbers listed in Table 1 (GSE221521, GSE184050,
GSE185011 and the further series tabulated there). The authors did not
redistribute the raw data and have no special access privileges to them. The
derived datasets underlying every figure and table in this manuscript (per-cohort differential-expression results, meta-analysis tables, deconvolution
output, stability and signature assessments, enrichment results and motif
analyses) are provided as Supporting Information files and are deposited in
the project repository cited under Code availability.

**Code availability.** A public repository
(https://github.com/usamamanzoor1121-pixel/t2d-blood-lncrna, MIT licence) holds
the Nextflow-orchestrated reference-preparation and cohort-assembly code with
pinned dependency versions
in `requirements.txt`. The code for the analyses reported here is available in
the same repository, with promoter sequences committed so the motif step
reproduces offline without network access.

> **[AUTHOR ACTION REQUIRED BEFORE SUBMISSION].** PLOS ONE requires that "all
> data and related metadata underlying the findings reported in a submitted
> manuscript should be deposited in an appropriate public repository", with
> deposition at submission, and notes that "failure to comply with community
> standards may result in rejection". The analysis code and derived outputs for this
> study are not yet in the public repository, and no DOI has been minted for
> them. The two
> paragraphs above are written as they will read once that deposition has
> happened and **must not be submitted before it has**. A Zenodo deposit of the analysis code and
> outputs would satisfy the DOI requirement. This is an outstanding
> author decision.

**Ethics statement.** This study is a secondary analysis of publicly available,
de-identified human gene expression data obtained from NCBI GEO (accessions in
Table 1). Ethical approval and participant consent were obtained by the
original studies. No additional institutional review board approval was
required for this reanalysis, and the authors had no access to identifiable
participant information.

**AI use disclosure.** *(The authors have elected to use the target journal's
required form of words; the text below stands in until that policy is confirmed
against PLOS ONE's current editorial policies and is **not** presented as the
final disclosure.)* AI assistance was used for code implementation, analysis
scripting, documentation and manuscript drafting under author direction. All
scientific decisions, interpretation, verification of citations and final
approval are the authors'. AI tools did not perform scientific validation and
did not independently verify biological conclusions. Every analysis script is
accompanied by tests with documented expected outputs.

**Author contributions.** Usama Manzoor designed the analysis pipeline.
Ayesha Khalid contributed to manuscript preparation. Haseeb Raza and Usama
Manzoor contributed to writing the analysis scripts. Yulia A. Medvedeva
supervised the research.

> **[AUTHOR QUERY: AD-02].** Two items are unresolved and are not resolved
> here. First, **Haseeb Raza is named as a contributor but is not in the author
> list of record** (Usama Manzoor, Ayesha Khalid, Yulia A.
> Medvedeva) and no affiliation was supplied; whether he should be added as an
> author or named in the Acknowledgments is an authorship decision the authors
> must make. Second, PLOS ONE uses CRediT contributor roles at submission;
> expressing the statement in CRediT terms was marked "unsure" by the authors,
> so it is given in prose and will need mapping to CRediT roles in the
> submission system. Please confirm.

**Acknowledgments.** *(Required section for this journal; to be completed by the
authors.)*

**Funding.** *(To be supplied by the authors. PLOS ONE requires a funding statement
naming each funder and grant number, or an explicit statement that the research
received no specific funding.)*

**Competing interests.** *(To be supplied by the authors.)*
