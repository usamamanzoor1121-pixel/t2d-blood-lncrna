# Stage 8 design — functional enrichment and biological interpretation

Branch `scientific-revision-medvedeva`. Written **before** implementation, per
[`docs/revision_protocol.md`](revision_protocol.md) §A3. Not edited once results
exist; departures are recorded as deviations in Part B of the protocol
(next free id: **B24**).

Addresses review item **9** ("no enrichment analysis") and review Phase **5.1**
("enrichment only on the reproducible intersection, biotype-aware; correct
background universe, not whole-genome; prefer rank-based methods; run coding and
non-coding subsets separately").

**The objective is to test whether the stability-filtered protein-coding set
carries interpretable functional structure, and to characterise honestly what
the lncRNA arm can and cannot support.** A negative enrichment result is a
result. No threshold is relaxed, no background is widened, and no pathway
narrative is reconstructed, to produce one.

---

## 0. What the audit established before any design choice

Recorded here because two of these findings change what Stage 8 can claim.

### 0.1 "82 moderately stable protein-coding genes" is a row count, not a gene count

`docs/stage7_validation_report.md` §4.1 reports **82** moderately stable
protein-coding genes. Re-reading
`results/revised/stage7/stability_classification.csv.gz` directly:

| | value |
|---|---|
| rows with `track=protein_coding`, `model=unadj`, `stability_class=moderately stable` | **82** |
| **distinct `canonical_id` among those rows** | **60** |
| rows by method | welch_t 43, DESeq2 18, edgeR 14, limma_voom 7 |
| genes moderately stable under exactly 1 / 2 / 3 / 4 methods | 45 / 11 / 1 / 3 |

The Stage 7 classifier is keyed on **(gene, method, model)**, and §4.1's table is
produced by `groupby(["track","stability_class"]).size()` — a row count. 82 is
therefore **60 biological genes counted once per DE method under which each
qualified**. The same arithmetic applies to every other cell of that table
(lncRNA 1 row = 1 gene; `other` 13 rows = 7 genes; protein-coding
cohort-dependent 31 rows = 28 genes).

**Stage 8 consequence.** Part 2's instruction — verify identifiers, remove
duplicate biological genes, verify the final input count — resolves this
deterministically: the primary enrichment input is the **60 distinct
protein-coding genes**. Nothing is added to or removed from the Stage 7 class;
only the per-method duplication is collapsed, which is what an enrichment input
requires. Both numbers are reported side by side everywhere, and the Stage 7
report wording is corrected as a deviation rather than quietly reinterpreted.

### 0.2 Most of these genes are method-specific

Only **3 of 60** are moderately stable under all four DE methods; **45 of 60**
under exactly one. Restricted to the same 60 genes, other methods' rows classify
them **inconclusive 150** and **cohort-dependent 8** times. The set is a union
over methods, not a four-method consensus, and is described that way throughout.

### 0.3 Nothing in the set is validated

No gene in any track reached "highly stable" (significant in the full analysis
and in all 7 leave-one-cohort-out analyses). The 60 genes are **a
stability-filtered exploratory set** — never "a reproducible T2D gene
signature", never "validated", never "a biomarker panel". This wording is fixed
here, in advance.

### 0.4 Audit of the remaining Part 1 items

| Item | Finding |
|---|---|
| Significance rule behind the set | `padj_fe_stratum < 0.05` (fixed-effect inverse-variance, BH **within coverage stratum**), `ALPHA=0.05`, `MIN_LOO_SIGNIFICANT=5` of 7 — `scripts/stage7/leave_one_out.py` |
| Evaluable protein-coding universe (unadj, k>=3) | **13,220** distinct genes — welch_t 13,220; DESeq2 / edgeR / limma-voom 12,541 each |
| Evaluable lncRNA universe | **984** at k>=3; by coverage: k=3 390, k=4 205, k=5 150, k=6 145, **k=7 94** |
| Stage 6 significant protein-coding | 148 rows / **99 genes** (unadj); 186 rows / 111 genes (both models) |
| Stage 6 significant lncRNA | 10 rows / **7 genes** (unadj); 14 rows / 9 genes (both models) |
| Original manuscript candidates | **10**: EPHA2, TPCN1, ZBED3, LAS1L, TM9SF4, GABPB1-AS1, LINC02044, ENSG00000261799, SIGLEC17P, H2AFY (`scripts/meta_analysis/original_vs_revised.py::ORIGINAL_CANDIDATES`, sourced from `docs/stage3_annotation_report.md` §A.2) |
| Identity layer to reuse | `scripts/lib/gene_identity.py` + `results/revised/annotation/symbol_harmonisation_map.csv`; `canonical_id` in the Stage 6/7 tables is already its output |
| Annotation resources already in the repo | GENCODE v44 GTF, `gene_annotation_v44.csv.gz` (coords/strand/biotype/sub_biotype/divergent_promoter), `symbol_annotation_v44.csv.gz`, HGNC complete set |

### 0.5 Environment

`venv/` had been deleted by a prior disk-cleanup pass
(`PROJECT_CLEANUP/02_CLEANUP_RESULT.md`, 492 MB recovered) and was rebuilt at the
**exact** six pinned direct versions (Python 3.10.12, pandas 2.3.3, numpy 2.2.6,
scipy 1.15.3, statsmodels 0.15.0, matplotlib 3.10.9, requests 2.34.2).
statsmodels 0.15.0 pulls `formulaic`/`narwhals`/`wrapt`, which post-date
`requirements.txt`'s transitive block; recorded as a deviation.

**WSL has no working DNS on this machine** (`nameserver 10.255.255.254` does not
resolve; raw IP routing works; `sudo` is password-locked, so `/etc/resolv.conf`
cannot be repaired). All network fetches are therefore performed from the Windows
side and landed in `data/reference/`; all computation runs in the WSL venv
offline. Recorded as a deviation.

---

## 1. Gene sets — four distinct inputs, never merged

| id | Set | Definition | n (genes) |
|---|---|---|---|
| **S1** | **primary** — stability-filtered exploratory set | `track=protein_coding`, `model=unadj`, `stability_class=moderately stable`, de-duplicated to distinct `canonical_id` | **60** (82 gene x method rows) |
| **S2** | Stage 6 meta-analysis significant, protein-coding | `padj_fe_stratum < 0.05`, `model=unadj`, Track A | 99 |
| **S3** | original manuscript candidates, harmonised | the 10 above, after the Stage 3/6 identity layer; protein-coding members only for ORA | 10 (fewer testable) |
| **S4** | Stage 7 positive controls | PC-B neutrophil granule (16), PC-T sex (9), PC-X erythroid (5), PC-G TXNIP (1) | 31 |

**S1 is primary. S2–S4 are sensitivity inputs.** They are analysed separately
and compared; they are never pooled into one list. S4 is included only where
statistically appropriate — it is a **method check on the enrichment code**
(a set defined by a biological function should recover that function), not a T2D
finding, and is labelled as such. Using this project's own candidates as
positive controls would be circular (`docs/stage7_design.md` §1.2); S3 is
analysed as an input under test, not as a control.

## 2. Background universe — pre-specified, never whole-genome

The background is the set of genes **actually eligible to have been selected** by
the analysis that produced the input set. For S1 and S2 that is the Stage 6
whole-blood meta-analysis, protein-coding track, unadjusted model, k>=3
contributing cohorts.

| id | Background | n | Used for |
|---|---|---|---|
| **B1** | **primary** — union of protein-coding genes with a Stage 6 Track A result (unadj, k>=3) | **13,220** | S1, S2, S3 (coding), S4 |
| **B2** | four-method intersection (genes that also have a DESeq2/edgeR/limma-voom result) | 12,541 | sensitivity |
| **B3** | method-matched: for each gene x method row, that method's own universe | 12,541 / 13,220 | sensitivity |
| **B4** | all GENCODE v44 protein-coding genes | ~20,000 | sensitivity — **to demonstrate the distortion**, never as primary |

B4 is run precisely because it is the wrong choice: the difference between B1 and
B4 quantifies how much of any apparent enrichment is an artefact of whole-blood
assay coverage rather than biology. If a term is significant only under B4, that
is reported as a background artefact.

**Reported for every analysis**: total eligible background genes; background
genes with at least one annotation in that database; background genes without;
input genes mapped; input genes unmapped; genes actually tested after term-size
filters.

## 3. Databases and provenance

| Resource | Version / access | File |
|---|---|---|
| GO ontology | `data-version: releases/2026-07-26` | `data/reference/go-basic.obo` |
| GO human annotations | GAF 2.2, `date-generated 2026-05-21` | `data/reference/goa_human.gaf.gz` |
| KEGG | pathway release 2026/11/09, 588 maps; accessed 2026-11-13 | `kegg_pathway_hsa_{list,link}.tsv` |
| Reactome | database version **98**; accessed 2026-11-13 | `NCBI2Reactome_All_Levels.txt`, `ReactomePathways.txt`, `ReactomePathwaysRelation.txt` |
| HGNC | complete set, fetched Stage 3 | `data/reference/hgnc_complete_set.txt` |
| GENCODE | v44 | `data/reference/gencode.v44.annotation.gtf.gz` |

Identifier bridges are HGNC-authoritative: symbol -> `entrez_id` for KEGG and
Reactome, symbol -> `uniprot_ids` plus symbol match for GO. Every unmapped
identifier is listed, never dropped silently. No resource is substituted for
another without saying so.

**GO annotation handling, fixed in advance**: annotations qualified `NOT` are
excluded; evidence code `ND` is excluded; all remaining evidence codes are
included and their composition is reported, with an **IEA-excluded sensitivity
run** so that a result resting entirely on electronic inference is visible as
such. Terms are propagated to ancestors under the true-path rule over `is_a` and
`part_of` only, within each aspect separately.

## 4. Statistics, fixed in advance

- **Test**: one-sided Fisher's exact test (over-representation) on the 2x2 table
  of (in set / not in set) x (annotated to term / not), computed on the
  restricted background. The equivalent hypergeometric survival probability is
  asserted against it in tests.
- **Effect size**: enrichment ratio = (k/n)/(K/N); the conditional-MLE odds
  ratio with a 95% CI; and `k` reported in full, so a two-gene term cannot
  masquerade as a pathway.
- **Term-size filter, pre-set**: terms whose background-annotated size is
  between **5 and 500 inclusive**, and with **k >= 2** input genes, are tested.
  Terms outside this are written to a separate untested list with their reason,
  not discarded.
- **Multiple testing**: Benjamini–Hochberg, applied **within one family per
  (gene set x database x GO aspect x background)**. Family sizes are recorded in
  every output row (`bh_family_size`). No correction is ever pooled across
  databases or across gene sets, and no family is re-cut after seeing the
  p-values.
- **Significance**: BH-adjusted p < 0.05. Raw-p-only terms appear in the tables
  with their adjusted value alongside and are **never** described as findings.
  If nothing survives, that is the stated result.
- **Rank-based complement** (review 5.1): a two-sided Mann–Whitney U test of each
  term's genes against the rest of B1 on the Stage 6 fixed-effect z ranking — a
  secondary analysis that does not depend on the significance cut which defined
  S1/S2, corrected in its own family.
- **Driver-gene diagnostic**: for every term reaching BH < 0.05, a
  leave-one-gene-out recomputation. If removing any single input gene lifts the
  adjusted p above 0.05, the term is flagged `single_gene_driven`.

## 5. lncRNA arm — descriptive annotation only

**No ORA is run on the lncRNA set.** The reasons are measured, not stylistic:
only 1 lncRNA is moderately stable; 984 are evaluable at k>=3 but just 94 across
all seven cohorts; GO/KEGG/Reactome coverage of lncRNAs is sparse and largely
inferential; and `docs/stage7_validation_report.md` §3 found no reliable
replication criterion for this track. Applying a protein-coding ORA machine to a
handful of genes would manufacture a narrative out of annotation bias.

Instead, a **descriptive annotation table** per candidate, from GENCODE v44 and
HGNC: harmonised identifier, current symbol, transcript ids, locus, biotype,
sub-biotype, strand, nearest protein-coding gene, distance, genomic relationship
(intergenic / antisense / intronic / divergent / other), tissue-expression
evidence where available, existing functional evidence, published
diabetes/blood associations, annotation confidence, and limitations.

Candidates covered: **GABPB1-AS1**, **ZBED3** (note: `ZBED3` is
**protein-coding**, not an lncRNA — it is an original candidate carried along in
the lncRNA discussion, and is labelled correctly here), **LINC02044**,
**SIGLEC17P**, **ENSG00000261799**, plus the 1 moderately stable and 3
cohort-dependent lncRNAs from Stage 7.

**Fixed in advance**: proximity is not function. A nearest-gene relationship is
reported as a genomic fact and never as a regulatory claim. No candidate is
called a biomarker. Where functional evidence is absent, the table says absent.

## 6. Original candidate reassessment

All 10 candidates, each given one disposition from a closed vocabulary fixed
here: **retained as exploratory**, **retained with major qualification**, **not
independently replicated**, **not evaluable**, **identifier artefact**,
**excluded — insufficient annotation**. Columns: identifier validity, unique
biological gene, measurability across cohorts, survives harmonisation, survives
the revised meta-analysis, directional consistency, LOCO stability class,
independent functional evidence, and any statistically supported enrichment
connection. **No candidate is removed from the table**, including the two that
Stage 6 already showed to be artefacts.

## 7. External evidence

Per record: source, access date, identifier, and three orthogonal flags —
experimental vs computational, human vs animal/cell-line, blood vs other tissue.
Conflicting findings are recorded, not reconciled away. Database co-expression
and predicted interactions are never counted as functional validation.
Literature is retrieved from Europe PMC (the Stage 7 precedent) from the Windows
side; **if a source cannot be opened, that is reported, and no substitute is
silently used.** No reference is written down that was not retrieved.

## 8. Outputs

All under `results/revised/stage8/`; tables 1–12 exactly as enumerated in the
Stage 8 task (primary input, background summary, GO BP/MF/CC, KEGG, Reactome,
sensitivity comparison, lncRNA annotation, candidate disposition, external
evidence, unmapped/unannotated), plus `stage8_tables.md`.

Figures are produced **only where they carry information**: a dot plot is drawn
only if at least one term reaches BH < 0.05 in that family; otherwise a p-value
calibration / QQ panel is drawn instead, because that is the honest picture of a
null result. No enrichment network or gene-concept plot is drawn from
non-significant terms. Every figure regenerates from a committed script.

## 9. Validation

`tests/test_stage8.py`, run alongside the existing Stage 0–7 suites: identifier
resolution (including the H2AFY -> MACROH2A1 regression); duplicate prevention
(the 82 -> 60 collapse asserted exactly); biotype filtering; background
construction (B1–B4 sizes, and that no input gene is absent from its own
background); Fisher vs hypergeometric agreement; a **synthetic set with a planted
term** recovered at a known p and enrichment ratio, and a synthetic null set
recovering none; BH correctness against `statsmodels` and family-size
bookkeeping; GO true-path propagation on a hand-built toy ontology; lncRNA
annotation integrity (coordinates and nearest-gene distances recomputed
independently); candidate-disposition completeness (all 10 present, exactly one
disposition each, drawn from the closed vocabulary); and reproducibility of a
re-run.

## 10. Declared scope boundary

`docs/stage_tracker.md` lists Stage 8 as "functional enrichment **+ motif
re-run**". This milestone implements the enrichment and interpretation half
only. The HOCOMOCO v11 motif re-run against the Stage 3-corrected candidate list
is **not** attempted here and remains open — stated now so that it is not
mistaken for completed work.

## 11. Conclusions this stage is not permitted to draw

- That a pathway is implicated when no term survives correction.
- That a term is meaningful when one gene drives it.
- That an lncRNA has a function because of what it sits next to.
- That the 60 genes are a signature, panel, or biomarker set.
- That enrichment rescues a finding Stage 7 found to be cohort-dependent.
