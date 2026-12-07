# Stage 3 report — biotype annotation, and a gene-identifier problem that explains the candidate table

Date: 2026-11-11. Addresses review item 6 ("Candidates are post hoc and
biotype-blind") and Phase 1.4 ("Annotate every list by GENCODE biotype and
sub-biotype"). It also reports a **previously undocumented methodological problem
discovered while doing so**, which is not one of the review's 15 items but is the
mechanism behind three of them (items 6, 13, 14) and explains the top of the
manuscript's own candidate table.

Script: `scripts/annotation/build_gene_annotation.py`.
Outputs: `results/revised/annotation/`.

---

## Part A — The annotation layer the review asked for

### A.1 Sub-biotypes had to be derived, not read

GENCODE collapsed the former `antisense`, `lincRNA`, `sense_intronic` and
`sense_overlapping` gene biotypes into a single `lncRNA` biotype several releases
before v44. There is therefore **no sub-biotype field to read** in v44 — all 18,866
lncRNA loci carry one label. The sub-classes the review names are re-derived here
from genomic context against protein-coding loci, using the retired classes' own
definitions (overlap of gene spans for strand relationship; overlap of
protein-coding *exons* to separate intronic from overlapping):

| Derived lncRNA sub-biotype | Count | Share |
|---|---|---|
| intergenic (the old *lincRNA*) | 10,239 | 54.3% |
| antisense | 6,590 | 34.9% |
| sense_intronic | 1,169 | 6.2% |
| sense_overlapping | 868 | 4.6% |
| *(additional flag)* divergent promoter, ≤2 kb from a protein-coding TSS on the opposite strand | 3,001 | 15.9% |

Pseudogenes keep GENCODE's own already-sub-classified biotypes verbatim
(`processed_pseudogene` 10,146; `unprocessed_pseudogene` 2,609;
`transcribed_unprocessed_pseudogene` 961; `transcribed_processed_pseudogene` 512;
`rRNA_pseudogene` 497; and 7 smaller classes).

### A.2 The original manuscript's candidates, re-annotated

| Gene | Coarse class | GENCODE v44 biotype | Derived sub-biotype | Records | Ambiguous? |
|---|---|---|---|---|---|
| EPHA2 | protein_coding | protein_coding | — | 1 | No |
| TPCN1 | protein_coding | protein_coding | — | 1 | No |
| ZBED3 | protein_coding | protein_coding | — | 1 | No |
| LAS1L | protein_coding | protein_coding | — | 1 | No |
| TM9SF4 | protein_coding | protein_coding | — | 1 | No |
| GABPB1-AS1 | lncRNA | lncRNA | **antisense** (+ divergent promoter) | 1 | No |
| LINC02044 | lncRNA | lncRNA | **intergenic** | 1 | No |
| ENSG00000261799 | lncRNA | lncRNA | **intergenic** | 1 | No |
| SIGLEC17P | **lncRNA \| pseudogene** | lncRNA \| transcribed_unprocessed_pseudogene | intergenic \| transcribed_unprocessed_pseudogene | **2** | **Yes** |
| H2AFY | **no GENCODE v44 record** | — | — | 0 | see Part B |

This confirms the review's reading exactly — "the non-coding three span antisense
(GABPB1-AS1), intergenic (LINC02044), and pseudogene (SIGLEC17P) classes" — and
adds the sub-biotype labels and divergent-promoter flag the review asked for.

### A.3 SIGLEC17P's biotype was decided by GTF line order

`00_fetch_reference.py` assigns one biotype per symbol with
`df.drop_duplicates(subset="gene_symbol")`, which keeps whichever record appears
**first in the GTF**. In GENCODE v44, **343 symbols carry more than one gene record
and 249 carry records with conflicting biotypes**; **228 of those entered the
published meta-analysis**. SIGLEC17P is the highest-ranked of them (meta
p = 1.7×10⁻³) and carries two nested records:

- `lncRNA`, chr19:51,167,328–51,173,524 (+), 6,196 bp, tagged `overlaps_pseudogene`
- `transcribed_unprocessed_pseudogene`, chr19:51,167,338–51,167,883 (+), 546 bp

The pseudogene record sits **inside** the lncRNA record. Because every expression
matrix in this project is symbol-collapsed by summing, "SIGLEC17P" expression is
the sum over both overlapping features. The manuscript's Table 2 label "lncRNA
(pseudogene)" is, by accident, the most accurate description available — but it was
presented as a sub-biotype rather than as the unresolved annotation conflict it
actually is.

Impact on the headline biotype split: of the 7,393 genes labelled lncRNA,
**192 (2.6%) are biotype-ambiguous** (184 of them `lncRNA` vs
`transcribed_unprocessed_pseudogene`). The protein-coding set is essentially clean
(5 of 19,178). The new `symbol_annotation_v44.csv.gz` never silently picks one
value: ambiguous symbols are flagged and all competing biotypes retained.

### A.4 29% of the tested genes are neither lncRNA nor protein-coding

The manuscript reports only "0/7,393 lncRNA and 0/19,178 protein-coding." The
remaining **11,596 of 39,541 tested genes (29.3%)** are never mentioned:

| Biotype | Count |
|---|---|
| processed_pseudogene | 5,516 |
| unprocessed_pseudogene | 1,016 |
| miRNA | 978 |
| snRNA | 971 |
| misc_RNA | 884 |
| transcribed_unprocessed_pseudogene | 463 |
| snoRNA | 344 |
| others (incl. rRNA_pseudogene, IG/TR segments) | ~1,400 |
| **no GENCODE v44 annotation at all** | **1,374 (3.5%)** |

Two consequences worth stating in the revision. First, the BH-FDR denominator
(39,541) includes ~3,300 small-RNA loci (miRNA/snRNA/snoRNA/misc_RNA) whose
quantification from standard poly-A-selected RNA-seq is unreliable, so they add
multiple-testing burden without contributing interpretable signal. Second, the
3.5% with no annotation at all are invisible in both reported biotype arms — and
that class turns out to matter a great deal (Part B).

---

## Part B — The gene-identifier problem (new finding, not in the review)

### B.1 The lncRNA arm and the protein-coding arm are not comparable

Coverage — how many of the 8 cohorts each gene was actually testable in — differs
drastically by biotype:

| | median n_studies | % testable in all 8 cohorts | % at the minimum (3) |
|---|---|---|---|
| **protein_coding** (n = 19,178) | **8** | **71.9%** | 3.0% |
| **lncRNA** (n = 7,393) | **3** | **3.2%** | 54.3% |

A protein-coding gene typically carries eight independent replications; a typical
lncRNA carries three. The paper's central comparison — "does the lncRNA layer show
reproducible signal the way protein-coding genes do?" — is therefore made between
two arms with incomparable evidence by construction, and the lncRNA arm is the
weaker one. This is not a subtle statistical point: it is the premise of the paper.

### B.2 Two identifier-namespace fractures cause it

**Fracture 1 — unnamed loci exist in only 3 cohorts.** 3,681 analysed "genes" are
Ensembl IDs used as symbols (GENCODE v44 genuinely sets `gene_name` to the
Ensembl ID for loci without an HGNC symbol, so this mapping is *correct*, not a
bug). **All 3,681 have n_studies = 3 — without exception** — and always the same
three: GSE114192, GSE154881, GSE280402, i.e. precisely the three cohorts whose
source files are Ensembl-ID-indexed. The five symbol-indexed cohorts never report
unnamed loci at all. **2,748 of them are lncRNA — 37.2% of the entire lncRNA
arm.** So the most discovery-relevant part of the lncRNA layer (uncharacterised
loci) is structurally capped at 3-cohort coverage and can never replicate more
widely.

**Fracture 2 — deprecated symbols exist in only the other cohorts.** 1,374
analysed symbols have no GENCODE v44 record, overwhelmingly because they are
superseded HGNC symbols (visible in the first few: `SARS`, `HARS`, `NARS`,
`CARS`, `ATP5A1`, `AIM1`, `PRUNE`, `ADCK3`, `H1FX`, `HIST1H3I`, `AGPAT6`,
`CXorf21`…). These cluster by cohort the opposite way: **631 (45.9%) are measured
in exactly {GSE153315, GSE184050, GSE185011}** and 389 more in
{GSE153315, GSE185011, GSE221521}. For contrast, of the 38,167 *current* symbols,
exactly **1 (0.0%)** has that 3-cohort set while 14,166 are measured in all eight.

The cleanest demonstration is `H2AFY` / `MACROH2A1` — the same locus under two
symbol vintages, with **perfectly disjoint, exactly complementary** cohort sets:

| Symbol | Cohorts | n | meta p | padj | concordance |
|---|---|---|---|---|---|
| H2AFY | GSE153315, GSE184050, GSE185011 | 3 | 6.4×10⁻⁶ | **0.126** | **100%** |
| MACROH2A1 | GSE114192, GSE154881, GSE181143, GSE221521, GSE280402 | 5 | 0.269 | 0.908 | mixed |

No cohort measures both. The same pattern repeats for `H2AFY2`/`MACROH2A2`. The
manuscript's **second-ranked gene** is therefore one half of a split locus — the
half consisting of the three cohorts in which it happened to trend consistently
downward (log2FC −1.41, −0.52, −0.18), while the other five cohorts' data for the
same gene sit elsewhere in the table showing mixed directions (+0.13, −0.36,
+0.19, +0.45, −0.05) and no signal.

### B.3 The concordance discount gives its largest reward to the weakest evidence

The published score is `mean_log2FC × (2 × concordance_fraction − 1)`, described in
the manuscript as penalising genes "that did not have consistent directions across
the cohorts." At three cohorts, perfect concordance earns a multiplier of exactly
**1.0 — no discount whatsoever** — and perfect concordance at three cohorts is a
coin-flip outcome:

| n_studies | genes at 100% concordance | expected by chance (random signs) |
|---|---|---|
| 3 | **24.5%** (2,249 / 9,177) | **25.0%** |
| 8 | 0.3% (47 / 14,166) | 0.78% |

At n = 3 the observed rate (24.5%) matches the chance expectation (25.0%) almost
exactly, so "100% directional concordance across 3 cohorts" carries essentially
**zero evidential value** — yet it receives the maximum possible concordance
credit. At n = 8 it is genuinely informative (0.3% observed, below the 0.78%
chance rate). The discount therefore operates backwards with respect to evidence
strength.

### B.4 The result: the top of the candidate table is an artefact

Of the manuscript's nine top-ranked genes, **six are identifier-fracture
artefacts**:

| Rank | Gene | n | padj | Status |
|---|---|---|---|---|
| 1 | ENSG00000261799 | 3 | 0.126 | unnamed locus — Ensembl-indexed trio only |
| 2 | H2AFY | 3 | 0.126 | deprecated symbol — other vintage trio; locus continues as MACROH2A1 (p = 0.27) |
| 3 | SARS | 3 | 0.398 | deprecated symbol (now SARS1) — same vintage trio |
| 4 | ENSG00000213600 | 3 | 0.398 | unnamed locus — Ensembl-indexed trio |
| 5–7 | EPHA2, LAS1L, TM9SF4 | 8 | 0.398 | **genuine 8-cohort genes** |
| 8 | ENSG00000269903 | 3 | 0.398 | unnamed locus — Ensembl-indexed trio |
| 9 | ENSG00000259985 | 3 | 0.398 | unnamed locus — Ensembl-indexed trio |

Unnamed loci are **15/100** of the top 100 against a 9.3% background, and
**4/20** of the top 20. The #1 gene's own per-cohort evidence is one cohort at
p = 1.2×10⁻⁵, one at p = 0.038, and one at **p = 0.62** — no evidence at all — yet
it is credited with 100% concordance.

### B.5 What this does and does not change

**It does not overturn the headline null.** No gene reached FDR significance, and
removing artefactual top-ranked entries makes that null cleaner, not weaker.

**It does invalidate specific claims**: that ENSG00000261799 is meaningfully "the
gene closest to significance"; that H2AFY is a 100%-concordant candidate; and any
reading of "100% directional concordance" as evidence for a 3-cohort gene. It also
means the manuscript's lncRNA-versus-protein-coding comparison needs an explicit
coverage caveat, because the two arms differ by a median of five cohorts of
replication evidence.

**It is the mechanism behind three of the review's items** — 6 (post-hoc,
biotype-blind candidates), 13 (replication criterion unbenchmarked) and 14
(small-cohort instability unquantified) — and gives each a concrete, quantified
cause rather than a general concern.

### B.6 Fixing it

The design choice is recorded in
[`docs/decision_reports/meta_analysis_coverage_bias.md`](decision_reports/meta_analysis_coverage_bias.md)
rather than settled unilaterally, because changing the replication criterion
changes the primary analysis. The options are: harmonise identifiers to a single
namespace before meta-analysis (HGNC alias resolution for deprecated symbols is
feasible — `genenames.org` was verified reachable this session); raise or
coverage-stratify `min_studies`; replace the linear concordance discount with a
binomial-probability weighting that cannot saturate at n = 3; and report
`n_studies` alongside every candidate. All four are compatible.

---

## Part C — Identifier harmonisation, done and quantified

`scripts/annotation/harmonise_gene_symbols.py` resolves the deprecated symbols
against HGNC's own complete set (`hgnc_complete_set.txt`, 17 MB, downloaded this
session), preferring `prev_symbol` (a formal assertion that this symbol *was* this
gene) over `alias_symbol` (informal synonym), and refusing to guess where a
deprecated symbol maps to more than one current symbol.

### C.1 Resolution rate

| | Count | Share of the 1,374 unannotated |
|---|---|---|
| resolved to a single current symbol | **936** | 68.1% |
| ambiguous (>1 candidate — left unresolved, not guessed) | 5 | 0.4% |
| not in HGNC at all (retired entries, clone-based names like `AC092620.2`) | 433 | 31.5% |
| *of the resolved: via `prev_symbol`* | 920 | |
| *of the resolved: via `alias_symbol`* | 21 | |

### C.2 822 loci were analysed twice

Of the 936 resolved symbols, **822 have their current-symbol counterpart also
present in the analysed gene set** — i.e. 822 loci were counted as two separate
genes. **808 of them (98.3%) have perfectly disjoint cohort sets**, which is the
conclusive signature of a vintage split: no single cohort can report one gene under
two symbols, so disjointness is expected if and only if the split is driven by
each cohort's annotation vintage.

The deprecated half systematically looks better than the current half, and for the
same structural reason set out in Part B.3 — it has fewer cohorts and therefore
gets free concordance credit:

| Deprecated | Current | n cohorts (old / new) | p (old) | padj (old) | concordance (old) | p (new) | padj (new) |
|---|---|---|---|---|---|---|---|
| **H2AFY** | MACROH2A1 | 3 / 5 | 6.4×10⁻⁶ | **0.126** | **100%** | 0.269 | 0.908 |
| **SARS** | SARS1 | 3 / 5 | 6.3×10⁻⁵ | **0.398** | **100%** | 0.277 | 0.908 |
| **HARS** | HARS1 | 3 / 5 | 5.1×10⁻⁴ | 0.398 | 100% | 0.431 | 0.941 |
| **CBWD5** | ZNG1E | 5 / 3 | 1.3×10⁻³ | 0.529 | 100% | 0.146 | 0.874 |
| MESDC1 | TLNRD1 | 3 / 5 | 1.4×10⁻³ | 0.529 | 100% | 0.858 | 0.992 |
| ATP5A1 | ATP5F1A | 3 / 5 | 2.1×10⁻³ | 0.580 | 100% | 0.039 | 0.787 |
| ASNA1 | GET3 | 3 / 5 | 2.7×10⁻³ | 0.604 | 100% | 0.557 | 0.959 |
| CARS | CARS1 | 3 / 5 | 2.7×10⁻³ | 0.604 | 100% | 0.148 | 0.874 |
| NARS | NARS1 | 3 / 5 | 3.3×10⁻³ | 0.604 | 100% | 0.250 | 0.907 |
| AGPAT6 | GPAT4 | 3 / 5 | 3.6×10⁻³ | 0.604 | 100% | 0.659 | 0.971 |

**Four split loci have their deprecated half inside the published top 100**
(H2AFY, SARS, HARS, CBWD5) — including the manuscript's **second-ranked gene**.

### C.3 The H2AFY case, verified against the authority rather than asserted

HGNC's own record, read directly from the downloaded file:

> `hgnc_id=HGNC:4740`, `name='macroH2A.1 histone'`, `prev_symbol='H2AFY'`,
> `location=5q31.1`, `ensembl_gene_id=ENSG00000113648`

So `H2AFY` is a formally superseded symbol for `MACROH2A1`, confirmed from HGNC's
`prev_symbol` field, not from recollection. The same check confirms
`H2AFY2 → MACROH2A2`, `SARS → SARS1`, and `ATP5A1 → ATP5F1A`.

### C.4 What remains unfixable by harmonisation

Harmonisation repairs Fracture 2 (deprecated symbols) for 936 symbols and merges
822 split loci. It does **not** repair Fracture 1: the 3,681 unnamed loci are
genuinely absent from the five symbol-indexed cohorts' source files, so no mapping
can recover coverage that was never measured. Those loci — 2,748 of them lncRNA,
37.2% of the lncRNA arm — remain structurally capped at 3-cohort coverage, and the
revised analysis must handle them by coverage stratification and honest disclosure
rather than by pretending the coverage exists. The 433 symbols absent from HGNC
entirely likewise stay unresolved, and are reported as such.

---

## Reproducing this stage

```bash
python3 scripts/annotation/build_gene_annotation.py     # ~80 s
python3 scripts/annotation/harmonise_gene_symbols.py    # ~20 s, needs
#   data/reference/hgnc_complete_set.txt (downloaded from
#   https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt)
```
