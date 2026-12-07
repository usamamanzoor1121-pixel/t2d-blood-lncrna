# Stage 8 — functional enrichment and biological interpretation

Branch `scientific-revision-medvedeva`. Pre-specified in
[`docs/stage8_design.md`](stage8_design.md), committed as `0af04fb` **before**
any Stage 8 result existed. Every number below is read from a committed CSV in
`results/revised/stage8/`; the assembled tables are in
[`results/revised/stage8/stage8_tables.md`](../results/revised/stage8/stage8_tables.md).

Addresses review item **9** ("no enrichment analysis") and review Phase **5.1**.

---

## Summary

**One enrichment finding survives every diagnostic: the 60-gene
stability-filtered set is enriched for neutrophil / secretory granule
components.** It reaches BH-adjusted p = 4.9×10⁻⁴ (GO:CC *specific granule
lumen*, 5 genes, 18.1× enrichment) and BH = 8.4×10⁻³ (Reactome *Neutrophil
degranulation*, 9 genes, 4.5×), it is not carried by any single gene or any
single HGNC gene family, and it survives removing all electronically inferred
annotations.

**It converges with the one externally established whole-blood T2D signal this
project recognises** — the IMI-DIRECT neutrophil granule module (n = 2,916,
PMID 33261667) — **but it is not independent of it.** The 60-gene set shares two
genes with that module's canonical members (CAMP, MMP8). Removing those two
leaves only one of the eighteen terms below BH 0.05 (*specific granule lumen*,
at 0.049). The right reading is a second, partially overlapping observation of
the same biology, not an independent replication.

**Everything else fails its diagnostics.** The GO:BP dsRNA-response terms are
single-gene driven and vanish entirely once electronic annotations are
excluded. The mitochondrial-ribosome terms are carried by one gene family
(MRPL22/33/34). No KEGG and no GO:MF term survives correction at all.

**The lncRNA arm supports no functional interpretation.** Only one lncRNA in the
whole project is moderately stable (BAIAP2-DT) and no functional study of it was
retrieved in any tissue. Of the ten original manuscript candidates, **none** is
retained as exploratory.

**Stage 8 does not change the Stage 7 conclusion.** It adds coherence to the
protein-coding arm and removes the last basis for a lncRNA narrative.

---

## 1. Methods

### 1.1 Why the enrichment code is written here rather than taken off the shelf

The methodological requirement that dominates this stage is the **background
universe**: enrichment must be tested against the genes that were actually
eligible to be selected, not against all human genes. Most packaged ORA tools
assume a whole-genome background, and substituting one is either awkward or
silent. The statistics needed — a one-sided hypergeometric test and
Benjamini–Hochberg — are already used elsewhere in this project, so the
dependency cost of a package is not justified by the arithmetic it would do.

`scripts/enrichment/ora.py` therefore computes the p-value as the hypergeometric
survival probability P(X ≥ k), which is exactly Fisher's exact test against the
`greater` alternative on the same 2×2 table; `tests/test_stage8.py` asserts the
two agree to 1×10⁻¹², and asserts both against a p-value computed from binomial
coefficients by hand. The survival form is used because it vectorises over tens
of thousands of terms, which is what makes the leave-one-gene-out diagnostic
affordable.

### 1.2 Resources and versions

| Resource | Version | Accessed |
|---|---|---|
| GO ontology (`go-basic.obo`) | `releases/2026-07-26` | 2026-11-13 |
| GO human annotations (`goa_human.gaf.gz`) | GAF 2.2, generated 2026-05-21T08:10 | 2026-11-13 |
| KEGG hsa pathways | release 2026/11/09, 588 maps | 2026-11-13 |
| Reactome | database version **98** | 2026-11-13 |
| HGNC complete set | fetched in Stage 3 | — |
| GENCODE | v44 | — |
| GTEx | v8, `datasetId=gtex_v8` | 2026-11-13 |

sha256 checksums, byte sizes and fetch URLs for all of these are in
`results/revised/stage8/annotation_resource_provenance.csv`.

### 1.3 Identifier bridging, and what was lost

Everything is resolved to **current HGNC symbols**, the namespace of
`canonical_id` in the Stage 6/7 tables this stage consumes. Bridges are
HGNC-authoritative, and an identifier that maps to more than one gene is
excluded as ambiguous rather than resolved arbitrarily — the rule
`scripts/lib/gene_identity.py` already established for the cohorts themselves.

| | mapped | unmapped |
|---|---|---|
| GO (904,644 annotation rows) | 19,522 products via UniProt, 126 via symbol | **19,233 products** |
| KEGG (40,028 gene–pathway links) | — | 279 links, **177 distinct genes** |
| Reactome (157,638 human rows) | — | 2,429 rows, **299 distinct genes** |

159 GO annotations pointed at 20 obsolete or unknown terms and were dropped with
a recorded count. GO annotations qualified `NOT` and those with evidence code
`ND` are excluded by construction. Terms are propagated to ancestors under the
true-path rule over `is_a` and `part_of` only, within each aspect separately.

### 1.4 Statistics, all fixed before results existed

- Term-size window **5 ≤ K ≤ 500** and minimum overlap **k ≥ 2**. Terms outside
  it are written to `untested_terms.csv.gz` with the reason, not discarded.
- Effect size: enrichment ratio (k/n)/(K/N), plus the conditional-MLE odds ratio
  with a 95% CI, plus `k` itself.
- **Benjamini–Hochberg within one family per (gene set × database × GO aspect ×
  background)**. 43 separate families were corrected; the realised family size is
  recorded in every output row, and the test suite recomputes every committed
  family from its raw p-values.
- Significance is BH < 0.05. Raw-p-only terms appear in the tables with their
  adjusted value alongside and are never described as findings.

### 1.5 The two diagnostics that were added after the first run

The first run produced a result that passes leave-one-gene-out and is
nevertheless almost entirely an artefact: gene set S2 returned **136 significant
Reactome pathways**, of which **112 contain H2AC14, H2AC8 and H4C1** and **62
rest on the identical seven-gene list** H2AC14, H2AC8, H2BC10, H3C12, H3C13,
H3C3, H4C1 — the replication-dependent histone cluster, which Reactome assigns
to every chromatin, rRNA-transcription and DNA-methylation pathway. Leave-one-out
correctly reported `single_gene_driven = False`: removing any one of seven
histone genes leaves six.

Two diagnostics were therefore added (`scripts/enrichment/diagnostics.py`):

- **Term redundancy** — significant terms are clustered by the Jaccard
  similarity of their input-gene sets (threshold 0.8, single linkage), so a
  count of terms can never be mistaken for a count of findings. S2's 136
  Reactome terms collapse to **22 clusters**, the largest holding **93** terms,
  over **44** distinct genes.
- **Gene-family drivers** — the whole HGNC `gene_group` contributing most of a
  term's input genes is removed at once and the family is re-adjusted. This
  flags **117 of those 136** S2 terms as `single_family_driven`.

A bug in the first version of both was found and fixed before any result was
reported: they re-derived the BH family from the size filter alone, so every
term was re-adjusted against thousands of terms the primary analysis never
tested, and consequently every term looked fragile. Both now re-adjust **within
the family that was actually tested** (`diagnostics._family_from_tested`), which
is the only comparison that means anything.

### 1.6 Rank-based complement

Review item 5.1 asks for rank-based methods in preference to ORA. A two-sided
Mann–Whitney U test of each term's genes against the rest of B1, on the Stage 6
fixed-effect *z*, is reported as a secondary analysis: it does not depend on the
significance cut that defined S1 and S2. It is corrected in its own families.

---

## 2. Primary gene-set definition

### 2.1 Stage 7's "82" is a row count; the gene count is 60

`docs/stage7_validation_report.md` §4.1 reports 82 moderately stable
protein-coding genes. The Stage 7 classifier is keyed on **(gene, method,
model)** and that table counts rows.

| | value |
|---|---|
| rows: `protein_coding`, `unadj`, `moderately stable` | **82** |
| distinct `canonical_id` | **60** |
| rows by method | welch_t 43, DESeq2 18, edgeR 14, limma-voom 7 |
| genes moderately stable under 1 / 2 / 3 / 4 methods | 45 / 11 / 1 / 3 |

Both numbers are correct and describe different things. The enrichment input is
the **60 distinct biological genes**: nothing was added to, or removed from, the
Stage 7 class — only the per-method duplication was collapsed, which is what an
enrichment input requires. The same arithmetic applies to the rest of that
table (lncRNA 1 row = 1 gene; `other` 13 rows = 7 genes; protein-coding
cohort-dependent 31 rows = 28 genes).

**This is a correction to the Stage 7 report's wording**, recorded as protocol
deviation B24.

### 2.2 The set is a union over methods, not a consensus

Only **3 of 60** genes (MCTS1, DIAPH1, GIMAP7) are moderately stable under all
four DE methods; **45 of 60** under exactly one. Restricted to the same 60
genes, the methods under which each did *not* qualify classify them
**inconclusive 150 times and cohort-dependent 8 times**.

### 2.3 Identifier verification

All 60 are current, approved HGNC symbols (0 legacy, 0 Ensembl-only, 0
unrecognised), all are `protein_coding` in GENCODE v44, there are no duplicates,
and all 60 are present in their own background. Verified in
`identifier_verification.csv` and asserted in the test suite.

### 2.4 The other three inputs

| id | Set | n |
|---|---|---|
| **S1** | stability-filtered exploratory set (primary) | **60** (82 rows) |
| S2 | Stage 6 Track A significant, `padj_fe_stratum < 0.05`, unadj | 99 (148 rows) |
| S3 | original manuscript candidates, harmonised | 10, of which **6** are protein-coding and testable |
| S4 | Stage 7 positive controls | PC-B 16, PC-T male 8, PC-X 5 (PC-G and PC-T female are single genes, below the k ≥ 2 floor, and were not run) |

---

## 3. Background-universe construction

| id | Background | n genes | Role |
|---|---|---|---|
| **B1** | protein-coding genes with a Stage 6 Track A result (unadj, k ≥ 3), any method | **13,220** | **primary** |
| B2 | four-method intersection | 12,541 | sensitivity |
| B3 | method-matched (welch_t 13,220; others 12,541) | — | sensitivity |
| B4 | all GENCODE v44 protein-coding symbols | 20,012 | **deliberately wrong**, run to measure the distortion |

Mapping statistics for the primary combination (S1 × B1):

| database | background genes | with annotation | input genes | input with annotation | input without | terms available | **terms tested** | **BH < 0.05** |
|---|---|---|---|---|---|---|---|---|
| GO:BP | 13,220 | 11,836 | 60 | 56 | 4 | 13,690 | 298 | **4** |
| GO:MF | 13,220 | 12,396 | 60 | 58 | 2 | 5,151 | 41 | **0** |
| GO:CC | 13,220 | 12,550 | 60 | 57 | 3 | 2,099 | 61 | **13** |
| KEGG | 13,220 | 6,033 | 60 | 33 | 27 | 373 | 22 | **0** |
| Reactome | 13,220 | 8,158 | 60 | 39 | 21 | 2,837 | 52 | **1** |

Across all 48 combinations, **3,351 terms were tested**. Note KEGG's coverage:
only 6,033 of 13,220 background genes and 33 of 60 input genes carry any KEGG
annotation at all, which is the main reason its 22-term family has little power.

### How background selection influences the result

This is not a cosmetic choice (Fig. S8c):

| database | B1 (13,220) | B2 (12,541) | B3:welch_t (13,220) | **B4 (20,012)** |
|---|---|---|---|---|
| GO:BP | 4 | 4 | 4 | **34** |
| GO:MF | 0 | 0 | 0 | **3** |
| GO:CC | 13 | 11 | 13 | **17** |
| KEGG | 0 | 0 | 0 | **1** |
| Reactome | 1 | 1 | 1 | **16** |

The three defensible backgrounds agree almost exactly. The whole-genome
background inflates GO:BP eight-fold and Reactome sixteen-fold. The mechanism is
plain: B4 contains ~6,800 protein-coding genes that **were never measurable in
whole blood in these cohorts**, so every blood-expressed term looks enriched
against it. Any term significant only under B4 is reported here as a background
artefact, not a finding.

---

## 4. GO results

### 4.1 Biological Process — 4 terms, all failing diagnostics

| term | k | ratio | BH | diagnostics |
|---|---|---|---|---|
| cellular response to exogenous dsRNA | 3 | 47.2 | 0.0071 | single-gene driven; lost without CAMP+MMP8 |
| cellular response to dsRNA | 3 | 41.3 | 0.0071 | same |
| response to exogenous dsRNA | 3 | 33.1 | 0.0095 | same |
| response to dsRNA | 3 | 28.7 | 0.0110 | same |

All four rest on the same three genes (CAMP, MAVS, STING1) and form **one
redundancy cluster, not four findings**. All four are single-gene driven. And
all four **disappear completely** when electronically inferred (IEA) annotations
are excluded: the IEA-free GO:BP family returns **0 significant terms of 243
tested**. This is not a finding.

### 4.2 Molecular Function — nothing

**No GO:MF term survives correction** (0 of 41 tested; 0 of 47 in the IEA-free
run). The ten smallest raw p-values are listed in `stage8_tables.md` T8.5 so the
result can be checked; none is a finding.

### 4.3 Cellular Component — 13 terms, two distinct findings

| term | k | ratio | BH | diagnostics |
|---|---|---|---|---|
| **specific granule lumen** | 5 | 18.1 | **0.00049** | passes both; **survives without CAMP+MMP8 (0.049)** |
| **tertiary granule** | 6 | 8.8 | 0.0012 | passes both; 0.052 without CAMP+MMP8 |
| **specific granule** | 6 | 8.6 | 0.0012 | passes both; 0.052 without |
| **tertiary granule lumen** | 4 | 17.3 | 0.0012 | passes both; 0.095 without |
| **secretory granule lumen** | 6 | 4.7 | 0.0120 | passes both; 0.121 without |
| **vesicle lumen** | 6 | 4.7 | 0.0120 | passes both; 0.121 without |
| **cytoplasmic vesicle lumen** | 6 | 4.7 | 0.0120 | passes both; 0.121 without |
| organellar / mitochondrial large ribosomal subunit | 3 | 12.7 | 0.0120 | **single-gene and single-family driven** |
| organellar / mitochondrial ribosome | 3 | 7.9 | 0.0362 | **single-gene and single-family driven** |
| ribosomal subunit | 4 | 5.0 | 0.0412 | **single-family driven** (MRPL22/33/34) |
| mitochondrial protein-containing complex | 4 | 4.9 | 0.0412 | **single-family driven** |

The granule terms survive the IEA-free run (*specific granule lumen* at BH
3.98×10⁻⁴). The mitochondrial-ribosome terms are entirely an observation about
one HGNC gene family, "Mitochondrial ribosomal proteins", and are reported as
such.

---

## 5. KEGG results

**No KEGG pathway survives correction for S1** (0 of 22 tested against B1; 1 of
21 against the inappropriate B4). Only 33 of the 60 input genes carry any KEGG
annotation, so this family is weak by construction as well as by result.

---

## 6. Reactome results

**One pathway survives: *Neutrophil degranulation* (R-HSA-6798695)** — 9 input
genes of 444 in the background, enrichment ratio 4.47, raw p = 1.6×10⁻⁴,
BH = 8.4×10⁻³, family size 52. It is neither single-gene nor single-family
driven. Its genes are **CAMP, CD93, CHIT1, CRISP3, DIAPH1, MMP8, RETN, SRP14,
STING1**.

Against the whole-genome B4 the same gene set returns 16 Reactome pathways; that
inflation is a background artefact (§3).

---

## 7. Sensitivity analyses

### 7.1 Across gene sets

| gene set | GO:BP | GO:CC | GO:MF | KEGG | Reactome | what it means |
|---|---|---|---|---|---|---|
| **S1** (60 stability-filtered) | 4 | 13 | 0 | 0 | 1 | primary |
| S2 (99 Stage 6 significant) | 2 | 9 | 1 | 4 | **136** | the 136 are 22 clusters; 117 are single-family driven |
| S3 (6 original candidates) | 2 | 1 | 0 | 0 | 0 | all 3 single-gene driven, 2 genes each |
| S4 PC-B (neutrophil granule) | 130 | 21 | 14 | 7 | 11 | machinery check — recovers its own definition |
| S4 PC-T male (Y-linked) | 5 | 0 | 8 | 0 | 3 | recovers histone demethylase activity (KDM5D, UTY) |
| S4 PC-X (erythroid) | 32 | 5 | 9 | 2 | 11 | recovers O₂/CO₂ exchange at 1322×, BH 3.0×10⁻¹² |

**The positive controls are what validate the code.** A gene set defined by a
biological function recovers that function, with the correct terms at the top.
They say nothing about T2D.

**S2's Reactome result is a worked example of why term counts mislead.** Its 136
"significant pathways" — ChAHP complex assembly, DNA methylation, RNA
Polymerase I Promoter Opening, SIRT1 negatively regulates rRNA expression, and
so on — are one observation about seven replication-dependent histone genes
appearing in S2.

### 7.2 Across backgrounds

Covered in §3: B1, B2 and B3 agree; B4 inflates severely.

### 7.3 Annotation-evidence sensitivity

Excluding IEA annotations (709,717 rows instead of 904,644): GO:BP **4 → 0**,
GO:MF 0 → 0, GO:CC 13 → 18. The granule terms strengthen slightly; the
dsRNA-response terms disappear. A result that rests entirely on electronic
inference is visible as such.

### 7.4 Removing the overlap with the Stage 7 positive control

S1 shares exactly two genes with PC-B's canonical members: **CAMP and MMP8**.
Removing them from the 60-gene set (n → 58) and re-adjusting within the same
family:

| term | BH before | BH after | still significant |
|---|---|---|---|
| specific granule lumen | 0.00049 | **0.049** | **yes** |
| tertiary granule / specific granule | 0.0012 | 0.052 | no |
| tertiary granule lumen | 0.0012 | 0.095 | no |
| Neutrophil degranulation | 0.0084 | 0.051 | no |
| secretory / vesicle / cytoplasmic vesicle lumen | 0.012 | 0.121 | no |
| the four dsRNA terms | 0.007–0.011 | 0.132 | no |

Three of eighteen terms remain below 0.05. This is the single most important
qualification in this report and is discussed in §11.

### 7.5 Rank-based complement

| database | terms tested | BH < 0.05 |
|---|---|---|
| GO:BP | 6,740 | 129 |
| GO:CC | 1,056 | 53 |
| GO:MF | 1,721 | 40 |
| KEGG | 360 | 8 |
| Reactome | 1,956 | 129 |

The rank-based test operates on the whole 13,220-gene ranking rather than a
60-gene list, so it is far better powered and is **not** a confirmation of the
ORA result; it is a different question (is a term's *distribution* of effect
sizes shifted?). Its full output is in `rank_based_enrichment.csv`. It is
reported for completeness and for review item 5.1, and no claim in this report
rests on it alone.

---

## 8. lncRNA descriptive annotation

No ORA was run on the lncRNA set, as pre-specified. The reasons are measured:
one moderately stable lncRNA exists in the entire project; 984 lncRNAs are
evaluable at k ≥ 3 cohorts but only 94 across all seven; and Stage 7 found no
reliable replication criterion for this track. Running a protein-coding ORA
machine over a handful of genes would manufacture a narrative out of annotation
bias.

| candidate | biotype | sub-biotype | locus | nearest coding gene | distance | relationship | WB cohorts | GTEx WB TPM | Stage 7 class |
|---|---|---|---|---|---|---|---|---|---|
| **BAIAP2-DT** | lncRNA | intergenic | chr17:81,029,130–81,034,881 (−) | BAIAP2 | 241 bp | divergent (head-to-head) | 7/7 | 2.24 | **moderately stable** |
| GABPB1-AS1 | lncRNA | antisense | chr15:50,354,944–50,372,202 (+) | GABPB1 | 0 | antisense, overlapping | 6/7 | 1.35 | cohort-dependent (2/7) |
| LINC00963 | lncRNA | intergenic | chr9:129,476,946–129,513,687 (+) | NTMT1 | 95,197 bp | intergenic | 6/7 | 9.72 | cohort-dependent (4/7) |
| TAPT1-AS1 | lncRNA | antisense | chr4:16,226,685–16,320,140 (+) | TAPT1 | 0 | antisense, overlapping | 6/7 | 0.93 | cohort-dependent (2/7) |
| SNHG19 | lncRNA | intergenic | chr16:2,154,792–2,155,405 (−) | TRAF7 | 293 bp | divergent | 4/7 | 4.25 | inconclusive |
| SIGLEC17P | lncRNA \| pseudogene | ambiguous | chr19:51,167,328–51,173,524 (+) | SIGLEC7 | 13,802 bp | intergenic | 5/7 | 2.62 | inconclusive |
| LINC02044 | lncRNA | intergenic | chr3:113,142,350–113,167,819 (−) | BOC | 43,184 bp | intergenic | **0/7** | **0.046** | not evaluated |
| ENSG00000261799 | lncRNA | intergenic | chr12:273,954–277,123 (−) | KDM5A | 2,934 bp | intergenic | 2/7 | 1.83 | not evaluated |
| **ZBED3** | **protein-coding** | — | chr5:77,072,072–77,087,285 (−) | ENSG00000285000 | 0 | antisense, overlapping | 7/7 | 0.33 | inconclusive (3/7) |

The nearest-gene calls were computed from GENCODE v44 coordinates and validate
independently against HGNC naming: `GABPB1-AS1` and `TAPT1-AS1` are called
antisense-overlapping, `BAIAP2-DT` divergent — exactly what "-AS1" and "-DT"
denote. **Proximity is a coordinate fact and is not evidence of regulation.**

Two observations worth recording:

- **LINC02044's exclusion is independently corroborated.** It was dropped from
  the revised gene universe for failing `edgeR::filterByExpr` in every cohort;
  its GTEx v8 whole-blood median is **0.046 TPM**. It is essentially not
  expressed in whole blood, which is an external confirmation of a decision made
  on internal grounds.
- **ZBED3 is protein-coding**, not an lncRNA. It is carried here only because
  the manuscript discussed it alongside the non-coding candidates.

Functional evidence per candidate is in §10. Where it is absent, the table says
absent.

---

## 9. Original candidate reassessment

All ten candidates, each with one disposition from the vocabulary fixed in the
design document. Dispositions are **computed** by `candidate_disposition.decide`
under a fixed rule precedence, and every row records the rule that fired; the
test suite recomputes all ten from their own evidence columns.

| candidate | → canonical | class | WB cohorts | sig. revised | LOCO | functional evidence | **disposition** |
|---|---|---|---|---|---|---|---|
| H2AFY | **MACROH2A1** | protein-coding | 7 | no | 0/7 | literature exists, none whole-blood T2D | **identifier artefact** |
| GABPB1-AS1 | GABPB1-AS1 | lncRNA | 6 | **yes** | 2/7 | yes (curated) | **retained with major qualification** |
| EPHA2 | EPHA2 | protein-coding | 4 | no | 0/4 | literature exists, none whole-blood T2D | not independently replicated |
| TPCN1 | TPCN1 | protein-coding | 7 | no | 2/7 | literature exists, none whole-blood T2D | not independently replicated |
| ZBED3 | ZBED3 | protein-coding | 7 | no (padj 0.0501) | 3/7 | **yes (curated)** | not independently replicated |
| LAS1L | LAS1L | protein-coding | 6 | no | 0/7 | literature exists, none whole-blood T2D | not independently replicated |
| TM9SF4 | TM9SF4 | protein-coding | 7 | no | 2/7 | literature exists, none whole-blood T2D | not independently replicated |
| SIGLEC17P | SIGLEC17P | lncRNA \| pseudogene | 5 | no | 0/7 | yes (curated) | not independently replicated |
| LINC02044 | LINC02044 | lncRNA | **0** | no | — | none retrieved | **not evaluable** |
| ENSG00000261799 | ENSG00000261799 | lncRNA | **2** | no | — | none retrieved | **not evaluable** |

**Counts: 0 retained as exploratory, 1 retained with major qualification, 6 not
independently replicated, 2 not evaluable, 1 identifier artefact.**

No candidate is a member of any term that survived correction
(`enrichment_connection` is "none" for all ten): the enrichment analysis
provides **no** support for any original candidate.

---

## 10. External evidence

All evidence was retrieved live and cached. **134 requests, 0 failures.** 1,464
literature records were retrieved across 23 genes; 18 records were curated into
`table_11_external_evidence.csv`, drawn from 13 distinct publications. The build
**fails** if a cited PMID is absent from the retrieved set, and the test suite
additionally asserts that every supporting quote appears verbatim in its
retrieved record.

### 10.1 A retrieval trap worth recording

A default Europe PMC query searches full text. Querying `"ZBED3"` returns 50
records of which **zero** name ZBED3 in the title or abstract — the large T2D
GWAS papers carry it only in their supplementary tables. Citing those as "ZBED3
evidence" from a hit count would be exactly the fabrication the design document
forbids. All curated claims therefore come from `TITLE_ABS`-scoped queries,
where the gene is genuinely discussed. Two further traps are documented in
`scripts/enrichment/fetch_external_evidence.py`: Europe PMC rejects
`sort=CITED_BY` with HTTP 503 (the field is `CITED`), and GTEx returns HTTP 200
with zero rows unless `datasetId` is passed — which would read as "not
expressed".

### 10.2 What the evidence actually supports

**The external corroboration of the primary finding** — Gudmundsdottir et al.,
*Genome Medicine* 2020, PMID 33261667, IMI-DIRECT, 2,916 participants, whole
blood, observational transcriptomics:

> "including a module of genes encoding neutrophil granule proteins with
> antibacterial properties for which the strongest associations with clinical
> traits and T2D status were observed"

The abstract names the association but **not its direction**, so direction is
measured here and never assumed — the same position Stage 7 took.

**ZBED3** has the strongest independent evidence of any original candidate, and
it is not whole-blood expression evidence:

- PMID 24283382 (*J Intern Med* 2014, human plasma): circulating ZBED3 protein
  is higher in impaired glucose tolerance and new-onset T2D, correlating with
  HOMA-IR and HbA1c. **A secreted protein, not a blood transcript.**
- PMID 23557703 (*Diabetes* 2013): ZBED3 risk-variant carriers show altered
  fasting/2-h glucagon in vivo. **Locus-level genetics in islet physiology.**
- PMID 22046406 (*PLoS One* 2011): ZBED3 is among the European GWAS T2D loci.
- PMID 19141611 (*JBC* 2009): ZBED3 binds Axin and activates Wnt/β-catenin.
  **Cell lines.**

None of this predicts that whole-blood *ZBED3 mRNA* differs in T2D, which is
what this project measured and did not find.

**GABPB1-AS1** has the only genuine mechanism among the lncRNA candidates
(PMID 31700067, *Sci Rep* 2019): it blocks GABPB1 translation, lowering PRDX5
and suppressing antioxidant capacity during ferroptosis — **in a liver cancer
cell line, with no blood and no diabetes component.**

**SIGLEC17P** is a pseudogene created by a single base-pair deletion in the
human lineage whose mRNA "is still expressed at high levels in human natural
killer cells" (PMID 22665810, PNAS 2012) — which explains why a measurable
blood transcript exists at a non-coding locus, without implying disease
relevance.

**BAIAP2-DT, the only moderately stable lncRNA in the project, has no
functional study in any tissue.** Its three retrieved records are TCGA-derived
prognostic signatures. **LINC02044 and ENSG00000261799 have no record naming
them at all.**

### 10.3 Granule-gene function, and one caveat about the enrichment

Curated UniProt annotations for the nine granule-cluster genes are in table 11.
Two are worth flagging because they qualify the finding:

- **RETN** (resistin) "seems to suppress insulin ability to stimulate glucose
  uptake into adipose cells... Potentially links obesity to diabetes" — though
  UniProt marks those statements "By similarity", i.e. inferred.
- **SRP14** and **DIAPH1** are *not* granule effectors. SRP14 is a signal
  recognition particle component; DIAPH1 is an actin nucleation factor. Their
  membership of "secretory granule lumen" reflects proteomic detection in
  granule fractions. **Part of the enrichment's gene support is annotation
  breadth rather than granule biology**, which is a reason to weight the smaller,
  more specific terms (*specific granule lumen*, 5 genes) over the broad ones.

GTEx v8 whole-blood medians confirm these are genuinely blood-expressed genes:
RETN 124.3, CAMP 68.9, SRP14 66.3, DIAPH1 59.8, MMP8 49.7, STING1 41.3, CD93
35.3, CRISP3 12.1, CHIT1 3.5 TPM.

---

## 11. Biological interpretation

**1. Do the 60 moderately stable genes show statistically significant functional
enrichment?** Yes. 18 terms reach BH < 0.05 against the primary background,
falling into 7 redundancy clusters. After diagnostics, **one** cluster stands:
neutrophil / secretory granule.

**2. Are any enriched pathways biologically coherent?** The granule cluster is.
Nine genes — CAMP, CD93, CHIT1, CRISP3, DIAPH1, MMP8, RETN, SRP14, STING1 —
converge on neutrophil granule content and degranulation, a coherent and
plausible whole-blood process, and one externally associated with T2D status in
a 2,916-participant cohort. The mitochondrial-ribosome and dsRNA-response
clusters are not coherent findings: each is one gene family or one small set of
genes appearing in nested terms.

**3. Are the findings driven by a small number of genes?** Yes, unavoidably. The
whole enrichment rests on 9 of 60 genes, and two of those nine (CAMP, MMP8) are
decisive: removing them costs 15 of 18 terms their significance. **Ten** of the
18 terms are single-gene driven and **six** are single-family driven; only
**eight** pass both diagnostics, and all eight are granule terms.

**4. Do the results survive alternative background definitions?** Yes, across
every defensible background (B1, B2, B3 give 4/13/1 significant terms for
BP/CC/Reactome, essentially identically). They do **not** survive the
*interpretation* placed on the whole-genome background B4, which inflates the
counts severalfold — but B4 is the wrong background, and its only role here is
to quantify that distortion.

**5. Are any findings consistent across independent analytical inputs?** Partly,
and the qualification matters.

- The granule biology appears in S1 (the stability-filtered set), in the S4 PC-B
  control, and in the external IMI-DIRECT study. That is three appearances.
- But PC-B is *defined* as neutrophil granule genes, so its recovery validates
  the code, not the biology. And S1 shares CAMP and MMP8 with PC-B; without them
  only one S1 term remains significant.
- So this is **one observation seen from two overlapping angles**, not
  independent replication. The honest statement is that a stability-filtered
  set drawn from these cohorts is enriched for the same biology a much larger
  external cohort identified, and that the present data are too thin to
  establish that enrichment independently of the two shared genes.

**6. Do the lncRNA candidates have credible functional evidence?** No. The only
moderately stable lncRNA (BAIAP2-DT) has no functional study in any tissue. The
only candidate with a real mechanism (GABPB1-AS1) was characterised in a liver
cancer cell line in a ferroptosis context, is cohort-dependent here (significant
in 2 of 7 leave-one-out analyses), and has no diabetes or blood link. Two
candidates have no literature at all.

**7. Is there sufficient evidence to support a mechanistic interpretation?** No.
Nothing here establishes mechanism. The granule enrichment is a compositional
and statistical observation about which genes appear together in an exploratory
set; it does not show that granule biology is altered in T2D, nor in which
direction, nor whether any of it is causal rather than a consequence of
differing neutrophil content between groups — which Stage 4 already showed
dominates these data (cell-composition adjustment removes 75–98% of
within-cohort DE signal).

**8. Does the functional analysis change the scientific conclusion from Stage
7?** No. It **sharpens** it in two directions:

- *Protein-coding arm*: the exploratory set is not a random collection. It
  carries one coherent, externally recognisable biological theme, which makes it
  a more defensible basis for a future, properly powered, composition-controlled
  study than Stage 7 alone implied. It remains exploratory and not a signature.
- *lncRNA arm*: the last possible support for the original narrative is removed.
  There is no enrichment basis, no functional evidence for the stable candidate,
  and no original candidate retained as exploratory.

### What this report explicitly does not claim

The 60 genes are not a signature, a panel, or a biomarker set. No pathway is
"implicated in T2D". No lncRNA has a function assigned on the basis of what it
sits next to. No term driven by one gene or one gene family is treated as a
finding. And no statistically unsupported result is rescued by biological
plausibility.

---

## 12. Limitations

1. **The primary finding is not independent of the positive control.** Two of
   nine granule genes are shared with PC-B; removing them leaves one of 18 terms
   significant. The set is too small to establish independence.
2. **Cell composition is the obvious confounder and is not controlled here.** A
   neutrophil-granule enrichment is exactly what differing neutrophil fractions
   between cases and controls would produce. Stage 4 measured that composition
   adjustment removes 75–98% of within-cohort DE signal. Stage 8 analysed the
   unadjusted model because that is the model the Stage 7 stability class was
   defined on; the adjusted model yields only 12 moderately stable rows
   (8 genes), too few for an enrichment input.
3. **ORA treats genes as exchangeable and ignores effect size and direction.**
   The rank-based complement partly addresses this but answers a different
   question.
4. **Annotation breadth inflates some terms.** SRP14 and DIAPH1 are in granule
   terms by proteomic detection rather than function (§10.3).
5. **GO/KEGG/Reactome coverage is uneven.** Only 33 of 60 input genes have any
   KEGG annotation; 21 of 60 have no Reactome annotation.
6. **Annotation databases are living.** Results are pinned to the versions in
   §1.2 and will drift with future releases.
7. **The lncRNA arm is descriptive by necessity**, not by preference: there is
   no adequately annotated lncRNA universe to test against.
8. **"Moderately stable" is a union over four DE methods**, not a consensus;
   45 of 60 genes qualify under exactly one method.
9. **No experimental validation of anything in this report exists**, in this
   project or in the retrieved literature, for whole blood in T2D.
10. **The motif re-run is not included.** `docs/stage_tracker.md` scopes Stage 8
    as "functional enrichment + motif re-run"; only the first half is
    implemented here, and the HOCOMOCO v11 re-run against the Stage 3-corrected
    candidate list remains open.

---

## 13. Reproducibility

Environment: Python 3.10.12 in the WSL venv, at the pinned versions in
`requirements.txt` (pandas 2.3.3, numpy 2.2.6, scipy 1.15.3, statsmodels 0.15.0,
matplotlib 3.10.9, requests 2.34.2).

```bash
# 0. environment (venv/ is gitignored and was rebuilt for this stage)
bash setup_env.sh && source venv/bin/activate

# 1. fetch the annotation resources listed in section 1.2 into data/reference/
#    (URLs and checksums: results/revised/stage8/annotation_resource_provenance.csv)

# 2. external evidence - the ONLY step that touches the network.
#    On this machine WSL has no working DNS, so it is run with the Windows
#    interpreter; anywhere with working DNS, the venv interpreter is fine.
C:\Python314\python.exe scripts\enrichment\fetch_external_evidence.py
python3 scripts/enrichment/build_external_evidence_table.py

# 3. enrichment, annotation and disposition - all offline
python3 scripts/enrichment/run_enrichment.py
python3 scripts/enrichment/lncrna_annotation.py
python3 scripts/enrichment/candidate_disposition.py

# 4. figures and the assembled tables
python3 scripts/enrichment/make_figures_stage8.py
python3 scripts/enrichment/summarise_stage8.py

# 5. validation
python3 tests/test_stage8.py        # 86 assertions
python3 tests/test_stage6_meta.py
python3 tests/test_stage7.py
Rscript tests/syntax_check.R
Rscript tests/test_hobotnica_reference.R
Rscript tests/test_welch_equivalence.R
Rscript tests/test_hobotnica_pipeline.R
```

`run_enrichment.py` completes in roughly two minutes and is deterministic; the
test suite re-runs one committed combination and asserts the p-values reproduce
exactly.

### Changes to the original analysis plan

| | change | recorded as |
|---|---|---|
| 1 | Stage 7's "82 moderately stable protein-coding genes" is a (gene, method, model) row count; the distinct-gene count is 60 | deviation **B24** |
| 2 | Two diagnostics (term redundancy, gene-family drivers) added after the first run exposed the histone artefact | deviation **B25** |
| 3 | `tests/test_stage6_meta.py` section 11 had silently skipped since Stage 6 (looked for `.csv`, file is `.csv.gz`); fixed, 3 assertions now run | deviation **B26** |
| 4 | `venv/` had been deleted by an earlier disk cleanup and was rebuilt; statsmodels 0.15.0 pulls transitive packages absent from `requirements.txt` | deviation **B27** |
| 5 | WSL has no working DNS on this machine; network steps run from the Windows side | deviation **B28** |
| 6 | Stage 8's motif re-run is not implemented; the stage is closed on its enrichment half only | deviation **B29** |
