<!--
Journal-specific overlay: Scientific Reports.

Only the framing sections live here. Methods, Results, figure legends, table
notes and references are carried through VERBATIM from
docs/manuscript_revised.md by scripts/manuscript/build_journal_manuscripts.py,
so no number and no limitation can differ between variants. The build then
re-runs the full numerical gate against this variant to prove it.

Adaptation rationale and the verified constraints it answers:
  * Title no more than 20 words, one scientifically accurate sentence.
  * Abstract no more than 200 words, UNSTRUCTURED, no references, no figures.
  * Main text no more than 4,500 words, excluding Abstract, Methods,
    References and figure legends.
  * Section order Introduction, Results, Discussion, Methods - Methods come
    AFTER the Discussion, which the builder handles.
  * Discussion must carry NO subheadings, so the Limitations subsection is
    folded into the Discussion as a bold lead-in with its numbered list
    intact - all 15 items are retained, none is dropped or merged.
  * No Conclusions section in the suggested structure, so its substance is
    carried by a short closing Discussion paragraph.
  * References limited to 60; the manuscript uses 32, so no trimming needed.
  * Data availability statement is mandatory.
The journal publishes technically sound work irrespective of perceived impact,
so the framing states plainly that the contribution is the sensitivity
measurement rather than a discovery. No conclusion is strengthened.
-->

## TITLE

Apparent whole-blood transcriptomic signal in type 2 diabetes is sensitive to
analytical choices: a seven-cohort reproducibility assessment

## RUNNING

Reproducibility of whole-blood transcriptomic signals in T2D

## ABSTRACT


Whole blood is attractive for type 2 diabetes (T2D) biomarker discovery, but
studies are small, disagree, and whether long non-coding RNAs (lncRNAs) carry
a reproducible signal is unassessed at scale. We reanalysed
seven public whole-blood cohorts (456 samples; 239 T2D, 217 control),
re-deriving every per-cohort estimate from primary expression data, then
varied the differential-expression method, replication criterion, cohort
inclusion, identifier handling and cell-composition adjustment one factor at a
time. No gene reached genome-wide significance under the published criterion
in any of its four variants, with no global p-value inflation. A
more sensitive synthesis returned significant genes, yet no gene in any track
met the stringent *highly stable* criterion (significant in the full analysis
and in all seven leave-one-out analyses, with the effect within ±25%),
although **60 distinct protein-coding genes and one lncRNA (BAIAP2-DT)** met
the weaker *moderately stable* criterion (≥5 of 7). Removing the most
influential cohort multiplied discoveries tenfold. Simulation showed correcting within
coverage stratum raises family-wise error roughly fourfold under a complete
null. Cell-composition adjustment removed most
within-cohort signal. The lncRNA conclusion is limited by testability, not a
demonstrated biological null. The contribution is the measurement of these
sensitivities, not a biomarker.

## KEYWORDS

type 2 diabetes; whole-blood transcriptome; long non-coding RNA;
reproducibility; cross-study meta-analysis; cell-composition confounding

## INTRODUCTION

Type 2 diabetes mellitus (T2D) involves systemic changes in energy handling and
immune function, much of which is visible in circulating blood cells. Whole
blood is therefore an attractive biomarker tissue: it avoids invasive sampling
and captures the monocyte, inflammasome and neutrophil biology implicated in
disease pathogenesis. In practice, individual whole-blood T2D expression studies
are small, use heterogeneous platforms, and frequently disagree about which
genes change.

Tkachenko et al. (2025) addressed this with a meta-analysis of eight public
whole-blood T2D cohorts [1], reporting 2,065 differentially expressed genes,
713 of them "integration-driven discoveries" not visible in any single cohort,
while stating the underlying problem plainly: "extremely poor overlap of DEGs
identified in various studies". Their analysis covered protein-coding genes
only. Long non-coding RNAs regulate gene expression, chromatin state and immune
signalling and have been implicated in T2D; Wang et al. (2026) proposed a
three-lncRNA blood panel from a small discovery/validation design [2].

We ask whether extending a replication-focused cross-study analysis to the full
lncRNA biotype reveals signal comparable to that reported for protein-coding
genes, whether that proposed panel shows cross-cohort support in independent
public data, and (the question the review prompting this work made unavoidable,
and this paper's main contribution) **how much of any apparent answer survives
changing the analytical choices.**

## DISCUSSION

**The negative result is robust.** Under the published criterion no gene
reaches FDR significance, before or after identifier harmonisation, with or
without the PBMC cohort, and in every variant of the criterion tested. The
p-value distribution shows no global inflation (λ = 1.08). And study-specific
assembly identifiers cannot be externally validated, an observation that
generalises beyond this dataset.

**Where the apparent signal comes from.** Harmonising identifiers changes
the candidate list, and two genes that rank highly before harmonisation prove
to be identifier artefacts rather than biology, which is why symbol vintage is a scientific and not a
clerical matter in cross-study work. The regulatory interpretation built on
promoter motifs does not survive comparison with real promoters. And the
candidate list's implicit stability does not survive leave-one-cohort-out
analysis.

**How much may be cell composition.** Most of it. Adjustment removes 75–98% of
within-cohort signal and leaves eight stable protein-coding genes. We cannot distinguish altered transcription within a cell type from an
altered mixture of cell types. This is not resolved here;
it is measured and disclosed.

**Cohort dominance and what the null licenses.** With cohorts ranging from 130
samples to 10, one cohort can determine the result: removing GSE221521
multiplies discoveries tenfold and replaces ~90% of the list. And the null is
not "no effect": at 4.8% power for a 1.20-fold change the analysis is close to
blind to small effects, while above about 1.6-fold it is genuinely constraining.
The honest statement is that no *large*, consistent, cross-cohort whole-blood
signal exists in these data at these sample sizes. Calibration is also not
false-discovery control: λ = 1.08 shows no global inflation but is silent about
whether discoveries survive cohort-specific confounding, and simulation shows
they often do not.

**Why the lncRNA evidence is weakest.** Not because lncRNAs were tested and
found null, but because most of them could not be tested at all. Cohort
coverage leaves three-quarters of the evaluable lncRNA track outside the reach
of the directional-replication rule, and no lncRNA positive control exists to
establish what signal the pipeline would have detected. The one moderately
stable lncRNA has no functional study in any tissue. The lncRNA question is
closer to unanswered than to answered negatively, and we report it as such.

**The neutrophil-granule observation remains a hypothesis, not independent
replication.** It agrees with the strongest whole-blood T2D association reported
by a 2,916-participant external study, but our set shares two genes with the
positive control supplying that evidence, and removing them leaves one term
significant. It is also precisely what differing neutrophil fractions between
cases and controls would produce, the dominant confounder here. It merits a
properly designed test.

**Why motif occurrence proved uninformative.** A short motif matches a 2.2 kb
promoter readily; 7.5–10.4% of an entire motif database does so in every
promoter we scanned. With a background of real promoters, nothing in our gene
set stands out. And a motif for a transcription factor that is not expressed in
blood cannot support a regulatory claim about blood.

**Limitations.** 1. **Cell composition is not resolved**, only measured. It
removes 75–98% of within-cohort signal and is the dominant alternative
explanation for every expression result here. 2. **Power is low for small
effects** (0.048 at 1.20-fold). Absence of significance is not evidence of
absence. 3. **lncRNA coverage is severely restricted** (984 of ~18,900 evaluable
at k≥3). 4. **No lncRNA positive control exists**, so the lncRNA arm has no
demonstrated sensitivity. 5. **One biological positive control failed**
(TXNIP), bounding what the pipeline is shown to detect. 6. **The granule
enrichment is not independent** of our own positive control. 7. **Motif
analysis is sequence-level only** and shows no enrichment against real
promoters. 8. **No formal cross-platform batch correction** in the primary
analysis, by design; a ComBat-seq comparison is reported separately. 9.
**Binary case–control design**: clinical severity metadata (HbA1c, duration,
treatment) are unavailable for most cohorts. 10. **GSE184050's tissue is
ambiguous** ("peripheral blood"); its removal is reported for every primary
result. 11. **Transcript-level resolution exists in only one cohort**, limiting
the Wang et al. panel assessment. 12. **Deconvolution used xCell, not
CIBERSORTx**, which was unavailable; scores are enrichment scores, not absolute
fractions. 13. **Six of nine promoter sequences were not archived** by the run that
first produced them and were re-fetched; the serving Ensembl release is
unrecoverable. 14. **Per-cohort exclusions were not independently verified**
against each source study's own quality control. 15. **Nested cross-validation
was possible in only three cohorts** (n ≥ 30 per group), and the small held-out
effect it found is concentrated in the smallest of those three, the opposite of
the ordering a shared signal would produce, in two cohorts that have no sex or
age metadata.

**What would be required, and what this work concludes.** For a whole-blood T2D
biomarker: cohorts large enough for the effect sizes actually in play; measured
cell composition; prespecified criteria benchmarked for false-discovery
behaviour under realistic heterogeneity; and validation in cohorts not used for
selection. For mechanistic lncRNA claims: sorted-cell or single-cell data,
transcript-level quantification in more than one cohort, and direct functional
evidence rather than sequence-level motif matches. These data do not establish a
robust, independently replicated lncRNA biomarker signature for T2D in whole
blood; apparent signals are sensitive to cohort composition, analytical method,
cellular composition, identifier coverage and validation design, and we quantify
each sensitivity rather than resolve it.

## STATEMENTS

**Data availability.** All primary data analysed in this study are publicly
available from NCBI GEO under the accessions listed in Table 1 and were not
redistributed. The derived datasets supporting every figure and table (per-cohort differential-expression results, meta-analysis tables, deconvolution
output, stability and signature assessments, enrichment and motif analyses)
are provided in the Supplementary Information.

**Code availability.** A public repository
(https://github.com/usamamanzoor1121-pixel/t2d-blood-lncrna, MIT licence) holds
the Nextflow-orchestrated reference-preparation and cohort-assembly code with
pinned dependency versions.
The code for the analyses reported here is available in the same repository.

> **[AUTHOR ACTION REQUIRED BEFORE SUBMISSION].** Scientific Reports requires a
> data availability statement as a mandatory section. The analysis code and derived
> outputs for this study are not yet in the public repository. The code availability paragraph
> above is written as it will read once that release has happened and **must not
> be submitted before it has**. This is an outstanding author decision.

**Ethics declarations.** Secondary analysis of publicly available de-identified
human gene expression data from NCBI GEO (accessions in Table 1). Ethical
approval and participant consent were obtained by the original studies. No
additional institutional review was required.

**Competing interests.** *(To be supplied by the authors.)*

**AI use disclosure.** *(The authors have elected to use the target journal's
required form of words; the text below stands in until that policy is confirmed
against Scientific Reports' current editorial policies and is **not** presented
as the final disclosure.)* AI assistance was used for code implementation,
analysis scripting, documentation and manuscript drafting under author
direction. All scientific decisions, interpretation, verification of citations
and final approval are the authors'. AI tools did not perform scientific
validation and did not independently verify biological conclusions.

**Author contributions.** Usama Manzoor designed the analysis pipeline.
Ayesha Khalid contributed to manuscript preparation. Haseeb Raza and Usama
Manzoor contributed to writing the analysis scripts. Yulia A. Medvedeva
supervised the research.

> **[AUTHOR QUERY: AD-02].** **Haseeb Raza is named as a contributor but is
> not in the author list of record** (Usama Manzoor, Ayesha
> Khalid, Yulia A. Medvedeva) and no affiliation was supplied; whether he should
> be added as an author or named in the Acknowledgements is an authorship
> decision the authors must make. Please also confirm the wording.

**Funding.** *(To be supplied by the authors.)*

**Acknowledgements.** *(Optional for this journal; to be completed by the
authors if required.)*
