# Stage 9 — proposed manuscript change set

Branch `scientific-revision-medvedeva`. This is a **proposed** change set, not an
edit: per the repository's convention the manuscript source
(`Manuscript-FINAL (2).docx`) is not modified here. Every recommendation below
cites the Stage 9 output that supports it.

Evidence: [`docs/stage9_motif_report.md`](stage9_motif_report.md),
[`docs/stage9_motif_audit.md`](stage9_motif_audit.md), and the tables under
`results/revised/stage9/`.

---

## A. Claims that must be removed or qualified

| # | Current text (location) | Problem | Action |
|---|---|---|---|
| **A1** | "Promoter motif analysis identified NR1H4 (FXR) motifs … for TPCN1 and SIGLEC17P as well as PPARA and VDR" (Abstract); "TPCN1's promoter carried motifs for PPARA, NR1H4 (FXR), and VDR … ZBED3 carried a HIF1A motif" (§3.4) | True of the reported rows, but **no statistical test was performed**: there is no background, no null model, no p-value and no multiple-testing correction anywhere in the original workflow. The matches are also not scarce — **58–80 of the 769 motifs clear the same threshold in every promoter scanned** (7.5–10.4% of the database), including the lncRNA and pseudogene promoters. | **Qualify.** Report the matches as scan output, state the proportion of the database that also qualifies, and remove any implication of enrichment. Replacement text in §B1. |
| **A2** | "for TPCN1 and SIGLEC17P, they demonstrated a logical, non-random motif pattern (PPARA, NR1H4/FXR, VDR, known regulatory factors involved in both lipid and carbohydrate metabolism) **that was not selected post-hoc from a larger group of candidate genes**" (Discussion) | Two separate problems. (i) The parenthetical is true of the *genes* but not of the *motifs*: the reported motifs are **10 retained from 58–80 that qualified per gene**, and 19 equally perfect (score 1.0) matches were discarded by that truncation — 8 of SIGLEC17P's 18. (ii) "Non-random" is asserted without any test. | **Remove the sentence.** It is the single strongest overclaim in the manuscript. A replacement is proposed in §B3. |
| **A3** | "NR1H4 (FXR) motifs **independently** at two of these loci" (Abstract, Manuscript.docx) | "Independently" implies corroboration. Two promoters each containing one of the ~60–80 motifs that qualify in any 2.2 kb promoter is not independent evidence. | **Delete "independently".** |
| **A4** | Metabolic-coherence argument resting on PPARA and NR1H4 (Abstract, §3.4, Discussion) | **NR1H4 (FXR) has a GTEx v8 whole-blood median of 0.00 TPM — tied last of 54 tissues (liver 39.1). PPARA is 0.71 TPM, the lowest of all 54 tissues.** A motif for a factor that is not expressed in the tissue under study cannot support a regulatory hypothesis in that tissue. (VDR at 7.3 TPM and HIF1A at 63.3 TPM *are* expressed in blood.) | **Remove the metabolic-coherence argument.** Retain, at most, VDR and HIF1A as factors that are at least present in blood — and still only as sequence observations. See §B2. |
| **A5** | "a −2000/+200 bp window around the **GENCODE-annotated** transcription start site" (§2.6) | The coordinates came from the **Ensembl REST gene lookup** (`data/reference/motif_gene_coords.json`), at **gene-level** bounds, not from GENCODE v44 and not from a transcript TSS. | **Correct the Methods.** See §B4. |
| **A6** | "The **nine most promising candidates**" (§2.6); Table 2's candidate list | The nine scanned genes are **not** the manuscript's candidate set. They include **LINC01160**, which appears nowhere in the candidate table, and omit **H2AFY** and **ENSG00000261799**, which are in it. | **State the scanned set explicitly** and reconcile it with Table 2, or explain the difference. |
| **A7** | Any text treating Stage 7's "82" as 82 genes | 82 is a count of **(gene, method, model) rows**; the distinct-gene count is **60**. | **Use both numbers.** See §B5. |

---

## B. Proposed replacement text

### B1 — Results §3.4 (replaces the current paragraph)

> **3.4 Promoter motif scan**
>
> Promoters of the nine scanned genes (−2000/+200 bp around the annotated gene
> start, both strands) were scanned against all 769 HOCOMOCO v11 human
> position-weight matrices. Between 58 and 80 motifs per promoter reached ≥85%
> of their own maximum achievable score — that is, **7.5–10.4% of the entire
> motif database qualifies in any one of these promoters**, including the
> lncRNA and pseudogene promoters. Of the motifs that qualified, 105 across the
> nine genes achieved a perfect consensus match (score 1.0). The ten
> highest-scoring motifs per gene were tabulated (Table 3; 90 rows), which
> discarded 19 further perfect matches.
>
> Because the original procedure compared each promoter only against the motif's
> own maximum score, and not against any background sequence, it cannot
> establish that any particular motif is over-represented. A re-analysis was
> therefore performed against two backgrounds: dinucleotide-preserving shuffles
> of the same promoters, and 200 real promoters of whole-blood-expressed
> protein-coding genes, with Benjamini–Hochberg correction across all 769
> motifs. For the stability-filtered 60-gene set, 44 motifs were
> over-represented relative to shuffled sequence but **none relative to real
> promoters** (observed hit fraction 0.406 against a background fraction of
> 0.386). The motifs that appear enriched against shuffled sequence are those
> that distinguish a promoter from random DNA of the same composition, not
> those that distinguish this gene set from other genes. Notably, the NR1H4
> model reported here is present in **72.5% of background promoters**, and the
> VDR model in 73.0%.
>
> These matches are therefore reported as **sequence-level observations only**.
> They are not evidence of transcription-factor binding, occupancy or activity,
> which would require ChIP-seq, ATAC-seq or reporter assays.

### B2 — Discussion, replacing the metabolic-coherence argument

> Two of the transcription factors whose motifs were matched are not
> meaningfully expressed in the tissue this study examines: in GTEx v8 whole
> blood, NR1H4 (FXR) has a median of 0.00 TPM — the lowest of all 54 tissues,
> against 39.1 TPM in liver — and PPARA has 0.71 TPM, also the lowest of 54.
> A promoter motif for a factor that is absent from the tissue cannot support a
> regulatory hypothesis in that tissue, and the apparent "metabolic" coherence
> of the matched set reflects the composition of the motif database rather than
> blood biology. VDR (7.3 TPM) and HIF1A (63.3 TPM) are expressed in blood, and
> HIF1A has documented transcription-factor activity in blood cell types; even
> for those, a motif match remains a sequence observation.

### B3 — Discussion, replacing the "not selected post hoc" sentence

> The motifs listed in Table 3 are the ten highest-scoring matches per gene out
> of the 58–80 that met the same threshold, so they are a selection from a much
> larger qualifying set rather than a distinctive signature. Nineteen further
> matches scored equally perfectly and were excluded by that cut-off alone.
> Moreover, the three "metabolic nuclear receptor" motifs are not three
> independent observations: PPARA, NR1H4 and VDR — together with RORG — fall
> into a single motif-similarity cluster (seven HOCOMOCO models, pairwise PWM
> correlation ≥0.80), reflecting their shared nuclear-receptor half-site. The
> apparent coherence of the matched set is a property of the motif database
> rather than of these promoters.

### B4 — Methods §2.6 (replaces the current paragraph)

> **2.6 Promoter motif scan**
>
> Gene coordinates for the nine scanned genes were retrieved from the Ensembl
> REST API (GRCh38) and are provided in `data/reference/motif_gene_coords.json`.
> The transcription start site was taken as the **gene-level** start coordinate
> for plus-strand genes and the gene-level end coordinate for minus-strand
> genes; no transcript-level TSS was used. A −2000/+200 bp window around that
> position was retrieved from the Ensembl REST sequence endpoint, strand-aware,
> giving 2,201 bp per gene. Sequences were scanned on both strands against all
> 769 human position-weight matrices of HOCOMOCO v11
> (sha256 `fc0120a9…`), scoring the single best position per motif as a
> log-odds ratio against a uniform base composition with a 0.01 pseudocount, and
> expressing it as a fraction of that motif's maximum achievable score. Motifs
> reaching ≥0.85 were retained, and the ten highest-scoring per gene were
> tabulated. **No background sequence set, statistical test or multiple-testing
> correction was applied at this step**; see [Stage 9 / the supplement] for a
> re-analysis that adds them.
>
> Note that one scanned gene, SIGLEC17P, carries two overlapping GENCODE v44
> records of conflicting biotype (lncRNA and transcribed unprocessed
> pseudogene). Their start coordinates differ by 10 bp, so the scanned window is
> essentially identical either way, but the locus's biotype label remains
> unresolved.

### B5 — Wherever the stability count appears

> …82 gene–method–model rows, corresponding to **60 distinct protein-coding
> genes** (a gene qualifying under more than one differential-expression method
> contributes more than one row).

---

## C. Proposed supplementary table descriptions

| Table | Content | Source file |
|---|---|---|
| S9.1 | Motif-analysis input sets, with provenance and gene counts | `motif_input_sets.tsv` |
| S9.2 | Gene → canonical identifier → locus → TSS → promoter window → scan status, for every gene in every set, including unmapped genes | `gene_coordinate_mapping.tsv` |
| S9.3 | Sequence-extraction accounting per set (requested, mapped, extracted, missing) | `sequence_extraction_summary.tsv` |
| S9.4 | Reproduction of the published motif table, row for row | `trackA_reproduction.tsv` |
| S9.5 | **All** motifs clearing the 0.85 threshold per gene — the 640 pairs of which 90 were published | `trackA_all_qualifying_motifs.tsv` |
| S9.6 | Motif enrichment against both backgrounds, with raw and BH-adjusted p-values and the family size | `motif_enrichment_results.tsv` |
| S9.7 | Motif redundancy clusters (PWM similarity ≥0.80) | `motif_redundancy_clusters.tsv` |
| S9.8 | Threshold, window and transcript-TSS sensitivity | `motif_sensitivity_summary.tsv` |
| S9.9 | Per-gene contributions and leave-one-gene-out for any surviving motif | `motif_gene_contributions.tsv` |
| S9.10 | lncRNA promoters: descriptive scan summary, no formal testing | `lncrna_motif_descriptive.tsv` |
| S9.11 | Transcription-factor external evidence, graded on six separate questions | `external_evidence.tsv`, `tf_evidence_verdict.tsv` |

Figures: `Fig_S9a` (motif saturation), `Fig_S9b` (observed vs background),
`Fig_S9c` (threshold sensitivity), `Fig_S9d` (TF whole-blood expression),
`Fig_S9e` (motif redundancy).

---

## D. The re-analysis verdict, as realised

The slot in §B1 is now filled from `docs/stage9_motif_report.md` §6.2. The
result is:

| gene set | n | vs shuffled DNA | vs real promoters |
|---|---|---|---|
| stability-filtered (primary) | 60 | 44 motifs at BH<0.05 | **0** |
| cohort-dependent | 28 | 13 | **0** |
| all-four-methods | 3 | 0 | 0 (too small to be informative) |
| Stage 8 granule | 9 | 0 | 1 (RORG — fails its diagnostics) |
| granule minus CAMP/MMP8 | 7 | 1 | 1 (the same RORG) |

**No motif is over-represented relative to real promoters in the primary gene
set.** The single promoter-background hit, RORG, is one gene away from
non-significance, is contradicted by its own sibling model RORA, and sits in the
same redundancy cluster as NR1H4/PPARA/VDR; it is reported in the supplement and
is not presented as a finding.

This does **not** describe the Stage 8 neutrophil-granule enrichment as
validated. That enrichment is not an independent replication, and the motif
analysis adds no support to it — the granule set yields zero enriched motifs
against shuffled DNA with or without CAMP and MMP8.

---

## E. One correction to a criticism, for fairness

Two concerns raised during the Stage 9 audit were checked and **partly
withdrawn**; the manuscript should not be asked to fix them as stated:

- **SIGLEC17P's biotype conflict.** The lncRNA and pseudogene records at this
  locus start 10 bp apart, so the scanned promoter window is 99.5% identical
  either way. The biotype label is genuinely unresolved (Stage 3 §A.3), but the
  motif scan is essentially unaffected.
- **The Ensembl-versus-GENCODE TSS discrepancy.** Four of the nine scanned genes
  have identical TSSs in both sources and give identical motif counts. Of the
  five that differ, four change by ≤1.7%. Only GABPB1-AS1 changes materially
  (76 → 62 motifs, −18.4%). The Methods wording still needs correcting (§A5),
  but the consequence is small.
