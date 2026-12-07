# Stage 9 — motif analysis: reproduction, statistical validation and interpretation

Branch `scientific-revision-medvedeva`. Pre-specified in
[`docs/stage9_motif_audit.md`](stage9_motif_audit.md), committed as `6fe890a`
**before** any Stage 9 analysis code existed. Resolves the carried-forward
deviation **B29**.

Every number below is read from a committed file under
`results/revised/stage9/`. Proposed manuscript text is in
[`docs/stage9_manuscript_changes.md`](stage9_manuscript_changes.md).

---

## Summary

**The published motif result reproduces exactly — and it does not survive being
tested.**

1. **Exact reproduction.** All 90 rows of `data/tables/promoter_motif_hits.csv`
   were re-derived with identical scores and identical positions, by executing
   the original `04_motif_analysis.py` code path.
2. **The original workflow contains no statistical test.** No background set, no
   null model, no p-value, no multiple-testing correction. The word
   "enrichment" cannot be applied to it.
3. **Motif matches of this kind are abundant, not notable.** Between 58 and 80
   of the 769 HOCOMOCO v11 motifs clear the same 0.85 threshold in **every**
   promoter scanned — 7.5–10.4% of the database, in protein-coding, lncRNA and
   pseudogene promoters alike. 640 motif–gene pairs qualified; 90 were
   published.
4. **Against a proper background, nothing is enriched.** For the 60-gene
   stability-filtered set, 44 motifs are significant against dinucleotide-
   shuffled DNA and **none of them survives against 200 real promoters**. The
   set's mean hit fraction is 0.403 against a background fraction of 0.382.
5. **The manuscript's headline motif is one of the commonest in the database.**
   The NR1H4 model it names is present in **72.5%** of background promoters
   (VDR 73.0%). Finding it in two promoters is expected, not evidence.
6. **The "coherent metabolic signature" is one motif, not three.** PPARA, NR1H4,
   VDR — and RORG — fall in a **single PWM-similarity cluster** (7 models, 4
   factors, correlation ≥0.80). They share the nuclear-receptor half-site.
7. **Two of the four named factors are absent from the tissue.** NR1H4 (FXR) has
   a GTEx whole-blood median of **0.00 TPM**, tied last of 54 tissues (liver
   39.1); PPARA is **0.71 TPM, lowest of all 54**.

**Verdict: the motif analysis is fully reproducible and its biological claims
are not supported.** Stage 9 can be closed; B29 is resolved.

---

## 1. Audit summary

The pre-implementation audit (`docs/stage9_motif_audit.md`) reconstructed the
original workflow in full from `04_motif_analysis.py`,
`04b_motif_scan_remaining.py`, the run logs, `motif_gene_coords.json` and the
manuscript's §2.6 / §3.4 / Table 3. Recovered: the 9-gene input, the Ensembl
gene-level TSS rule, the −2000/+200 strand-aware window, the exact REST
endpoint, the 769 motifs and their checksum, the scanning algorithm and its
uniform background and 0.01 pseudocount, the 0.85 threshold, and the
top-10-per-gene truncation. Unrecoverable and labelled as such: the Ensembl
release serving the sequence, and six of nine promoter sequences that were never
written to disk.

**One audit hypothesis was tested and refuted.** §4.2 predicted that, because 86
of the 90 published rows score exactly 1.0, the top-10 must be resolved by
MEME-file order. It is not: the retained set equals the first ten qualifying
motifs in file order for **0 of 9 genes**, because only 8–18 motifs per gene
reach 1.0, not ~60. The audit carries a marked correction and the error is
recorded as deviation **B30**. What survives is narrower and still real: the
truncation discards tied-equal evidence — **19 perfect matches were dropped**,
including **8 of SIGLEC17P's 18**.

---

## 2. Exact reproduction status

**Category 1 — exact reproduction**, by the vocabulary fixed in the audit §9.

| | |
|---|---|
| Original rows | 90 |
| Re-run rows | 90 |
| Matched | **90** |
| Missing in re-run | 0 |
| New in re-run | 0 |
| Identical score | 90 / 90 |
| Identical position | 90 / 90 |

Per-gene qualifying counts reproduce the original run logs exactly (EPHA2 78,
GABPB1-AS1 76, LAS1L 73, LINC01160 70, LINC02044 64, SIGLEC17P 80, TM9SF4 67,
TPCN1 74, ZBED3 58). Every promoter is 2,201 bp.

**One qualification, stated precisely.** Six of nine promoter sequences were
never saved by the original run; they were re-fetched from the committed
coordinates through the same endpoint. The three that *were* saved
(`data/reference/promoter_*.fa`) were used as the original bytes, and a direct
check during the audit confirmed that re-fetching GABPB1-AS1 returns a
byte-identical 2,201 bp sequence. Reproduction is therefore of the procedure
plus a verified sequence identity check, not of archived bytes for all nine.

Source: `trackA_reproduction.tsv`, `trackA_per_gene.tsv`.

---

## 3. Input-set definitions

| id | Set | n genes | Mapped to GENCODE v44 | Sequences extracted |
|---|---|---|---|---|
| **A** | the nine genes the original scanned | 9 | 9 | 9 |
| **B1** | Stage 7 "moderately stable" protein-coding (unadj), distinct genes — **82 (gene, method, model) rows → 60 genes** | **60** | 60 | 60 |
| B2 | subset of B1 stable under **all four** DE methods | 3 | 3 | 3 |
| B2b | subset of B1 stable under **exactly one** method | 45 | 45 | 45 |
| B3 | Stage 7 "cohort-dependent" protein-coding, distinct genes (31 rows) | 28 | 28 | 28 |
| B4 | Stage 8 neutrophil/secretory-granule cluster | 9 | 9 | 9 |
| B4b | B4 minus CAMP and MMP8 (the PC-B overlap) | 7 | 7 | 7 |
| C | Stage 8 lncRNA candidates (descriptive only) | 7 | 7 | 7 |

**No gene was unmapped and no sequence was missing in any set.** The 82 is never
used as a gene count anywhere in Stage 9; the test suite asserts this.

Track A's input set is **not** the manuscript's candidate table: it includes
**LINC01160**, absent from Table 2, and omits **H2AFY** and **ENSG00000261799**,
which are in it. Track A uses the set as actually scanned, because its question
is what the submitted analysis produced.

Source: `motif_input_sets.tsv`, `gene_coordinate_mapping.tsv`,
`sequence_extraction_summary.tsv`.

---

## 4. Resource and software provenance

| Resource | Version / identity |
|---|---|
| HOCOMOCO v11 (MEME) | 769 motifs, lengths 7–25 (median 13), sha256 `fc0120a98da88f81281bc143a03731f46a3ee39a239cdc51b002f75fe4994a66` |
| Input coordinates | `motif_gene_coords.json`, sha256 `4a6dd6cb74d1584e4d396565754f77fa0533f9f09f13fa0adf4278880dd1eebd`, assembly GRCh38 |
| Genome sequence | Ensembl REST `/sequence/region/homo_sapiens`, GRCh38; **release not recoverable** (the endpoint is unversioned) |
| Annotation | GENCODE v44 (committed GTF) for Tracks B/C |
| GTEx | v8, `datasetId=gtex_v8` |
| Scanner | `04_motif_analysis.py::scan_sequence` for Track A; a vectorised equivalent elsewhere, asserted equal to 2×10⁻¹⁶ |
| Environment | Python 3.10.12, WSL venv, `requirements.txt` pins |

Every promoter sequence used is committed under
`results/revised/stage9/sequence_cache/`, keyed by its exact genomic interval,
so the analysis re-runs offline. That is a deliberate departure from the
original, whose six unsaved sequences were the reason its result could not be
re-derived from committed files.

---

## 5. Methods

**Promoter definition.** The original's arithmetic, unchanged: TSS = gene start
(plus strand) or gene end (minus strand); window −2000/+200, strand-aware,
clamped at the contig start; 2,201 bp realised.

**Scanning.** Both strands, log-odds against a uniform base composition with a
0.01 pseudocount, keeping the single best-scoring position per (sequence,
motif), expressed as a fraction of that motif's maximum achievable score.
Primary threshold 0.85.

**Backgrounds.** Two, deliberately:

- **Dinucleotide-preserving shuffles** of the same promoters (50 per promoter,
  Altschul–Erikson Eulerian walk). Length, base composition and dinucleotide
  frequencies are matched by construction, so only base order differs. This asks
  whether the promoters differ from *random sequence of the same composition*.
- **200 real promoters** of protein-coding genes sampled from the Stage 6
  eligible universe (whole-blood-measurable genes), compared by Fisher's exact
  test. This asks whether these genes differ from *other genes* — which is the
  question actually being posed.

A whole-genome or uniform-random background was not used: it would make promoter
sequence trivially distinguishable.

**Two null statistics, and why.** The empirical shuffle p-value cannot fall
below 1/(R+1) = 0.0196 at R = 50. With 769 motifs in the BH family, the best
attainable adjusted p at rank 1 is 0.0196 × 769 = **15.08** — so **no motif
could reach BH < 0.05 on that statistic no matter how strong its signal**;
reaching a 6.5×10⁻⁵ raw p by permutation would need ~15,400 replicates per
promoter. Reporting "nothing is significant" from the floored statistic alone
would have presented a limit of the design as a property of the biology. The
same shuffles are therefore used a second way: each gene's per-motif hit
probability is estimated from its own shuffles (Jeffreys-shrunk), and the null
count across the set is the **exact Poisson-binomial** over those probabilities,
which is continuous and unfloored. Its assumptions — independence across genes
given the shuffle model, and sampling error in the per-gene probabilities — are
stated in the code and here. The implementation is verified against the binomial
and against brute-force enumeration in the test suite.

**Multiple testing.** Benjamini–Hochberg within one family per gene set, family
size **769** (the whole database), recorded in every row and re-verified by the
tests.

---

## 6. Results

### 6.1 How common is a motif match?

| Set | mean motifs clearing 0.85, per promoter | % of the 769-motif database |
|---|---|---|
| Track A's nine genes | 58–80 (range) | 7.5–10.4% |
| B1 (60 genes) | 76.8 (range 49–124) | **10.0%** |
| B4 granule (9) | 73.6 (range 63–83) | 9.6% |
| C lncRNA (7) | 62–88 | 8.1–11.4% |

Across Track A's nine promoters, **640 motif–gene pairs** cleared the threshold,
spanning **242 distinct motifs and 238 distinct transcription factors**. Seven
motifs qualify in **all nine** genes; 41 in five or more. The published table
reports 90 of those 640 pairs.

### 6.2 Enrichment against the two backgrounds

| Set | n genes | motifs at BH<0.05 vs **shuffled DNA** | motifs at BH<0.05 vs **real promoters** |
|---|---|---|---|
| **B1 stability-filtered** | 60 | **44** | **0** |
| B2 all-four-methods | 3 | 0 | 0 |
| B3 cohort-dependent | 28 | **13** | **0** |
| B4 granule | 9 | 0 | **1** (RORG) |
| B4b granule − CAMP/MMP8 | 7 | 1 (ZN770) | **1** (RORG) |

*(Under the floored empirical statistic the count is 0 everywhere, for the
arithmetic reason given in §5; it is reported in the table but is not the test.)*

**The two backgrounds disagree systematically, and the disagreement is the
result.** All 57 motifs significant against shuffled DNA in B1 and B3 vanish
against real promoters. For B1 the mean observed hit fraction is **0.403**
against a background fraction of **0.382**. What the shuffle test detects is
that a real promoter is not random sequence — true, and not a finding about
these genes. Figure `Fig_S9b` shows both panels side by side.

### 6.3 The manuscript's four named factors, in the 60-gene set

| Motif | genes with a hit (of 60) | fraction of 200 background promoters with a hit | BH vs shuffle | BH vs promoters |
|---|---|---|---|---|
| VDR H11MO.1.A | 44 | **0.730** | 0.075 | 1.00 |
| NR1H4 H11MO.1.B | 42 | **0.725** | 0.349 | 1.00 |
| PPARA H11MO.1.B | 11 | 0.220 | 1.00 | 1.00 |
| HIF1A H11MO.0.C | 8 | 0.175 | 1.00 | 1.00 |
| NR1H4 H11MO.0.B / PPARA H11MO.0.B / VDR H11MO.0.A | 0 | 0.000 | 1.00 | 1.00 |

**The NR1H4 motif the manuscript highlights is present in roughly three
promoters in four.** Observing it at TPCN1 and SIGLEC17P is the expected
outcome, not a signal.


### 6.4 How stable is the shuffle-background count itself?

Four runs of this analysis were executed while a seeding defect was found and
fixed (deviation **B33**: `hash()` is salted per process, so the shuffle draws
differed between runs). That accident supplies four effectively independent
shuffle ensembles, and the spread is informative:

| run | B1 (60 genes) | B3 (28 genes) | **promoter background, all sets** |
|---|---|---|---|
| pre-fix 1 | 43 | 18 | 0 / 0 / 0 / 1 / 1 |
| pre-fix 2 | 46 | 17 | 0 / 0 / 0 / 1 / 1 |
| post-fix (committed) | **44** | **13** | **0 / 0 / 0 / 1 / 1** |

The shuffle-background count is itself unstable to the random draw — B3 ranges
13–18 across ensembles — which is a further reason not to treat those motifs as
findings. **The promoter-background result was identical in every run**, because
Fisher's exact test against real promoters does not depend on the shuffles at
all. The conclusion of this stage rests on that column.

Source: `motif_enrichment_results.tsv`.

---

## 7. Multiple-testing results

- Motifs tested per set: **769** (the entire database); nothing was pre-filtered.
- BH family: one per gene set, size 769, recorded per row; families are never
  pooled across sets or backgrounds.
- Correction method: Benjamini–Hochberg, this project's own
  `meta_core.benjamini_hochberg`, re-verified against `statsmodels` and
  recomputed from the committed raw p-values by the test suite.
- Significant after correction: **44 / 0 / 13 / 0 / 1** against shuffled DNA and
  **0 / 0 / 0 / 1 / 1** against real promoters, by set as tabulated above.
- The empirical permutation statistic is reported alongside and is **floored at
  0.0196**; it cannot reach significance here and is not used to claim a null.

---

## 8. Background sensitivity

Covered in §6.2: the choice of background changes the answer from "44 enriched
motifs" to "none". This is the Stage 8 lesson in a different setting — a
background that the input set can trivially beat will always produce enrichment.

**Threshold sensitivity** (percentage of the database clearing the threshold,
per promoter, B1):

| threshold | 0.80 | **0.85** | 0.90 | 0.95 |
|---|---|---|---|---|
| % of database per promoter | 15.0 | **10.0** | 6.3 | 3.5 |

Even at 0.95 — a near-perfect match requirement — 3.5% of the database (about 27
motifs) still matches an average promoter. The threshold, not the biology, sets
how many motifs are "found".

**Window and transcript sensitivity** (B1, at the 0.85 threshold):

| variant | genes | mean motifs per promoter | % of database |
|---|---|---|---|
| −2000/+200 (primary) | 60 | 76.8 | 10.0 |
| −1000/+100 | 60 | 46.0 | 6.0 |
| −500/+500 | **49** (realised; see §14) | 39.8 | 5.2 |
| transcript (MANE/canonical) TSS | 60 | 76.3 | **9.9** |

Window size matters a great deal; **transcript-level versus gene-level TSS
barely matters at all** for this set (9.9% vs 10.0%).

**TSS source.** The Methods describe a GENCODE TSS; the analysis used Ensembl
gene bounds. For the nine scanned genes, four have identical TSSs in both
sources and give **identical** motif counts — a useful internal check. Of the
five that differ (−76 to +186 bp), four change by ≤1.7%; the exception is
**GABPB1-AS1, where a 186 bp shift changes the count from 76 to 62 (−18.4%)**.
The documentation error is real; its consequences are small except at that one
locus. Source: `tss_source_sensitivity.tsv`.

---

## 9. Motif redundancy

Clustering by maximum PWM correlation over all ungapped offsets and both
orientations (threshold 0.80), over the motifs significant anywhere plus the
four the manuscript names:

| cluster | models | distinct TFs | factors |
|---|---|---|---|
| **2** | **7** | **4** | **NR1H4, PPARA, RORG, VDR** |

**PPARA, NR1H4 and VDR are not three independent observations. They are one
binding preference** — the nuclear-receptor half-site — represented by seven
HOCOMOCO models. The manuscript's description of a "coherent, non-arbitrary
motif signature (PPARA, NR1H4/FXR, VDR)" is therefore a description of a single
redundant motif family, and the apparent coherence is a property of the
database, not of the promoters.

The one motif significant against real promoters, RORG, is in the same cluster.

Source: `motif_redundancy_clusters.tsv`.

---

## 10. Influential-gene analysis

Leave-one-gene-out was computed for every motif significant under either
background (47 motifs, 1,299 gene-level rows).

The one result that needs it is **RORG** in the granule sets, and it does not
hold up:

| check | outcome |
|---|---|
| Observed | 3 of 9 granule genes (DIAPH1, SRP14, STING1) |
| Background | **0 of 200** promoters |
| Fisher | p = 5.6×10⁻⁵, BH = **0.043** (B4); p = 2.4×10⁻⁵, BH = **0.018** (B4b) |
| Shuffle (Poisson-binomial) | BH = 0.90 (B4), 0.41 (B4b) — **not significant** |
| Leave-one-gene-out | removing **DIAPH1** drops it to p = 0.059 — **not significant** |
| Sibling model RORA | 1 of 9 observed, 2 of 200 background, p = 0.124 — **nothing** |
| Base rate | **208 of 769 motifs have zero background hits**, so extreme Fisher p-values are easy to generate at n = 9 |
| Redundancy | same cluster as NR1H4 / PPARA / VDR |

RORG also appears *more* significant in B4b than B4 — but only because removing
CAMP and MMP8 shrinks the denominator from 9 to 7 while the three contributing
genes are unchanged. That is arithmetic, not corroboration.

**Conclusion: RORG is not a finding.** It is one gene away from
non-significance, contradicted by its own sibling model and by the shuffle
background, and drawn from a 27%-of-database pool where a zero background rate
makes small-sample Fisher tests fragile.

Source: `motif_gene_contributions.tsv`.

---

## 11. Stage 8 overlap and dependence assessment

**The binding constraint is observed: the Stage 8 neutrophil/secretory-granule
enrichment is not an independent replication, and nothing here may be described
as confirming it.**

| question | answer |
|---|---|
| Are motif findings driven by CAMP or MMP8? | No — neither gene contributes to the only promoter-background hit (RORG: DIAPH1, SRP14, STING1). |
| Does removing both change the result? | The granule set yields **0** motifs against shuffled DNA with or without them; RORG remains the single promoter-background hit in both, and its apparent strengthening is a denominator effect (§10). |
| Is any signal driven by the remaining granule genes? | Only RORG, which fails its own diagnostics. |
| Is the result sensitive to the 60-gene definition? | Yes, entirely: the 60-gene set yields 43 shuffle-significant motifs and **0** promoter-significant ones; the 9-gene granule subset yields 0 and 1. |
| Does it persist in the 3-gene all-method subset? | **No.** B2 (DIAPH1, GIMAP7, MCTS1) yields 0 motifs under both backgrounds — and at n = 3 the analysis is too small to be informative either way. That is stated rather than reported as a null. |

**Motif analysis therefore adds no support to the Stage 8 pathway finding, and
is not capable of validating it.** The two analyses share genes, so any overlap
would have been additional analysis of overlapping evidence in any case.

---

## 12. lncRNA limitations

The lncRNA track is **descriptive only**; no formal enrichment test was run, as
pre-specified. The reasons are measured, not stylistic: seven candidates, one
of which (SIGLEC17P) has an unresolved biotype, and a saturation level that
makes a per-sequence scan uninformative.

| candidate | length | GC | motifs ≥0.85 | % of database | perfect matches |
|---|---|---|---|---|---|
| BAIAP2-DT | 2,201 | 0.676 | 68 | 8.8 | 9 |
| GABPB1-AS1 | 2,201 | 0.504 | 62 | 8.1 | 8 |
| LINC00963 | 2,201 | 0.508 | 88 | 11.4 | 11 |
| LINC02044 | 2,201 | 0.418 | 64 | 8.3 | 10 |
| SIGLEC17P | 2,201 | 0.445 | 80 | 10.4 | 18 |
| SNHG19 | 2,201 | 0.631 | 70 | 9.1 | 9 |
| TAPT1-AS1 | 2,201 | 0.542 | 80 | 10.4 | 17 |

These ranges are indistinguishable from the protein-coding sets (8.1–11.4% vs
10.0% mean for B1). **No lncRNA function is inferred from any of this**, and no
lncRNA result is merged with the protein-coding track.

**On SIGLEC17P's biotype conflict**, a criticism the audit raised and which
this stage partly withdraws: GENCODE v44 carries two overlapping records, an
lncRNA (chr19:51,167,328–51,173,524) and a transcribed unprocessed pseudogene
(51,167,338–51,167,883). Their starts differ by **10 bp**, so the scanned
promoter window is 99.5% identical either way. The biotype label remains
unresolved; the motif scan is essentially unaffected.

Source: `lncrna_motif_descriptive.tsv`.

---

## 13. External evidence

Retrieved live, cached, and curated under the six-question scheme Phase E
requires; the build fails if a cited PMID was never retrieved, and the test
suite checks every quote verbatim against its abstract. 295 literature records
across the four factors, 24 requests, 0 failures.

| factor | whole-blood expression (GTEx v8) | blood binding | regulates these genes | T2D link | whole-blood T2D-specific |
|---|---|---|---|---|---|
| **NR1H4 (FXR)** | **0.00 TPM — rank 54 of 54** | none retrieved | none retrieved | hepatic/enterohepatic only | **none** |
| **PPARA** | **0.71 TPM — rank 54 of 54** | erythroid progenitors (mouse/human, PMID 25970251) | none retrieved | none retrieved | **none** |
| VDR | 7.34 TPM — rank 14 | ChIP-seq, 2,776 sites, lymphoblastoid (PMID 20736230) | none retrieved | none retrieved | **none** |
| HIF1A | 63.3 TPM — rank 19 | B cells, mouse (PMID 29343683) | none retrieved | **type 1** diabetes monocytes (PMID 22403299) | **none** |

**No factor has evidence that it regulates any gene in this project, and none
has whole-blood type 2 diabetes-specific evidence.** The closest record is
peripheral-blood monocytes in **type 1** diabetes, which is a different disease
and a different cell fraction; it is labelled as such rather than counted.

The two factors carrying the manuscript's metabolic argument are the two that
are not expressed in the tissue the study examines.

Source: `external_evidence.tsv`, `tf_evidence_verdict.tsv`,
`tf_gtex_expression.csv`.

---

## 14. Limitations

1. **Reproduction used re-fetched sequence for six of nine genes.** The original
   never saved them. One direct byte-identity check passed; the others rest on
   the endpoint and coordinates being unchanged.
2. **The Ensembl release is unrecoverable**, so "same sequence" is inferred from
   GRCh38 stability and one verified check, not from a version record.
3. **The empirical permutation statistic is floored** at 1/51 and cannot reach
   BH significance with a 769-motif family. The Poisson-binomial statistic
   removes the floor but adds assumptions (independence across genes; sampling
   error in the per-gene probabilities).
4. **The real-promoter background is 200 promoters.** Larger would give more
   power to the Fisher comparison, which is the comparison that matters.
5. **The −500/+500 window variant covers 49 of 60 genes** — the Ensembl
   fetch, which answers in 5–15 s here, hit its wall-clock budget during the
   sensitivity variants. The realised count is reported rather than padded
   (deviation **B31**); the other variants are complete.
6. **n = 3 for the all-four-methods subset** is too small for enrichment testing;
   its zero is uninformative, not evidence of absence.
7. **Motif occurrence is not binding.** Nothing in this stage can establish
   transcription-factor occupancy or activity, which needs ChIP-seq, ATAC-seq or
   reporter assays.
8. **A null motif result says nothing about whether these genes matter.** It
   says the promoter sequence of this set is unremarkable among promoters.

---

## 15. Manuscript wording recommendations

The full traceable change set, with proposed replacement text for Results,
Discussion and Methods, is in
[`docs/stage9_manuscript_changes.md`](stage9_manuscript_changes.md). In outline:

1. **Remove** the Discussion sentence claiming a "coherent, non-arbitrary motif
   signature … not selected post-hoc". It is wrong twice over: the motifs *were*
   selected (10 of 58–80), and PPARA/NR1H4/VDR are one redundant cluster.
2. **Remove** the metabolic-coherence argument. NR1H4 and PPARA are not
   expressed in whole blood.
3. **Qualify** §3.4 and the Abstract: report that 7.5–10.4% of the database
   qualifies in any promoter, that the NR1H4 motif is present in ~73% of
   background promoters, and that **no motif is enriched relative to real
   promoters after correction**.
4. **Delete "independently"** from "NR1H4 motifs independently at two loci".
5. **Correct Methods §2.6**: Ensembl gene-level bounds, not a GENCODE TSS; state
   that no background, test or correction was applied at that step.
6. **State the scanned set explicitly** (nine genes including LINC01160,
   excluding H2AFY and ENSG00000261799) and reconcile it with Table 2.
7. **Carry both stability counts** wherever they appear: 82 gene–method–model
   rows, 60 distinct protein-coding genes.
8. **Do not** use any motif result to describe the Stage 8 granule enrichment as
   replicated.

The honest one-line summary for the manuscript: *the promoter motif matches
reported in the original analysis are reproducible, but they are not enriched
relative to an appropriate background and do not support a regulatory
interpretation.*

---

## 16. B29 disposition

**B29 is RESOLVED.** The motif re-run specified for Stage 8 has been carried out
in full: the original workflow was reconstructed and exactly reproduced,
re-analysed against two appropriate backgrounds with proper multiple-testing
correction, assessed for redundancy and influential genes, checked against the
Stage 8 granule set, and interpreted against external evidence.

No component was impossible. Two limitations are carried forward rather than
closed: the −500/+500 window variant is partial (B31), and the real-promoter
background is 200 promoters rather than a larger set. Neither affects any
conclusion in this report.

---

## 17. Reproducibility

```bash
# 0. environment
bash setup_env.sh && source venv/bin/activate

# 1. network steps (Windows interpreter here: WSL has no DNS, deviation B28)
C:\Python314\python.exe scripts\motif\fetch_promoters.py 55   # minutes budget
C:\Python314\python.exe scripts\motif\fetch_tf_evidence.py

# 2. everything else is offline
python3 scripts/motif/reproduce_original.py        # Track A
python3 scripts/motif/run_motif_analysis.py        # Tracks B/C/D + statistics
python3 scripts/motif/tss_source_sensitivity.py
python3 scripts/motif/build_tf_evidence_table.py
python3 scripts/motif/make_figures_stage9.py

# 3. validation
python3 tests/test_stage9.py          # 82 assertions
python3 tests/test_stage6_meta.py     # 59, 0 skipped
python3 tests/test_stage7.py          # 45
python3 tests/test_stage8.py          # 86
Rscript tests/syntax_check.R
Rscript tests/test_hobotnica_reference.R
Rscript tests/test_welch_equivalence.R
Rscript tests/test_hobotnica_pipeline.R
```

`run_motif_analysis.py` takes ~12 minutes (50 shuffles x 88 distinct promoters x
769 motifs). **Determinism was verified, not assumed**: two consecutive runs
produced a `motif_enrichment_results.tsv` that is **byte-identical**. Shuffles
are seeded per (gene, replicate) from one master seed using a fixed SHA-256
digest of the gene name - not Python's `hash()`, which is salted per process and
had previously made the ensemble differ between runs (deviation B33) - and every
output is written in sorted order.
