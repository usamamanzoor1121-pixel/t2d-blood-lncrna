# Decision report: gene-identifier fracture and the replication criterion

Date: 2026-11-11. Raised during Stage 3. This changes the **primary analysis
design**, so it is put to the author rather than settled in-session (review's own
condition: "scientific judgments … should remain with the authors").

## The problem, in one paragraph

The eight cohorts do not share a gene-identifier namespace. Three cohorts
(GSE114192, GSE154881, GSE280402) are Ensembl-ID-indexed and therefore report
3,681 unnamed loci that the other five never report at all; five cohorts use older
HGNC symbol vintages and therefore report 1,374 deprecated symbols (`SARS`,
`H2AFY`, `ATP5A1`, …) whose modern counterparts are reported by the other cohorts.
Because the meta-analysis keys on the symbol string, each fracture creates genes
with artificially low, **annotation-determined** cohort coverage (`n_studies` = 3
for every one of the 3,681 unnamed loci, without exception). The
concordance-discount score then gives those genes the *largest* possible
credit — a multiplier of 1.0, i.e. no discount — because at three cohorts
"100% directional concordance" occurs 24.5% of the time, essentially the 25.0%
chance rate. The result is that six of the manuscript's nine top-ranked genes are
artefacts of identifier handling rather than findings, and the lncRNA arm (median
coverage 3 cohorts) is not comparable to the protein-coding arm (median 8). Full
evidence: `docs/stage3_annotation_report.md` Part B.

## What is *not* in question

The headline result is unaffected: no gene reached FDR significance before, and
none will after. Fixing this makes the null cleaner. The decision below is about
what replaces the candidate table and how the replication criterion is defined —
not about whether the main conclusion changes.

## Options

**1. Identifier harmonisation only (minimum viable fix).**
Resolve deprecated symbols to current HGNC symbols before meta-analysis
(`genenames.org` was verified reachable this session, so the authoritative
alias/previous-symbol table can be used rather than guessed), merging split loci
such as `H2AFY`+`MACROH2A1`. Leave `min_studies = 3` and the concordance discount
as published. Effect: eliminates Fracture 2 and recovers full coverage for ~1,374
symbols; does **not** fix Fracture 1 (unnamed loci still exist in only 3 cohorts,
because the five symbol-indexed cohorts genuinely never measured them) and does
not fix the discount saturation at n = 3.

**2. Harmonisation + coverage-stratified reporting.**
As (1), plus report and rank candidates **within coverage strata** (genes testable
in 8 cohorts compared only against each other, 3-cohort genes likewise), and show
`n_studies` in every candidate table. Effect: the lncRNA-vs-protein-coding
comparison becomes like-for-like; unnamed loci are still analysed but never
compete directly against 8-cohort genes. Costs nothing statistically; changes the
presentation of the candidate table substantially.

**3. Harmonisation + a replication criterion that cannot saturate.**
As (1), plus replace the linear discount `(2 × concordance − 1)` with a weight
derived from the binomial probability of observing that many same-sign effects
under a null of random sign — so three-of-three (p = 0.25) is correctly treated as
weak while eight-of-eight (p = 0.0078) is treated as strong. Effect: directly
removes the backwards incentive. This is a genuine change to the published method
and would need to be presented as such, with the original criterion reported
alongside for comparison.

**4. Raise `min_studies`.**
Require, say, ≥5 cohorts. Effect: simple and defensible, but discards the entire
unnamed-locus class (2,748 lncRNAs, 37% of the lncRNA arm) — i.e. it would remove
most of the novel non-coding loci that motivated the paper. Not recommended alone.

## Recommendation

**Options 1 + 2 + 3 together, with option 4 rejected**, and with the original
criterion reported side by side so the change is auditable:

- (1) is unambiguously a bug fix — a locus split across two symbol vintages is one
  gene, and the current treatment lets the better-looking half be reported as a
  candidate while its other half sits elsewhere in the same table showing nothing.
- (2) is required for the paper's central claim to be meaningful at all; without
  coverage stratification, "lncRNAs show no reproducible signal" partly restates
  "lncRNAs were testable in fewer cohorts."
- (3) is the honest fix to a criterion the review already flagged as unbenchmarked
  (item 13), and Stage 7's simulation work will quantify both versions, so the
  change can be justified empirically rather than by assertion.
- (4) would hollow out the lncRNA layer that is the paper's reason to exist.

## What depends on this decision

- Stage 6 (revised cross-cohort meta-analysis) — the whole thing.
- Stage 7 (simulation benchmarking of the replication criterion; leave-one-cohort-out).
- The revised candidate table, and therefore Stage 8's motif re-run and enrichment
  input, and the revised manuscript's Results and Table 2.
- Supplementary tables S5/S6 (overlap and concordance per method) and S7
  (candidate biotype breakdown).

---

# Amendment, 2026-11-13: what Stage 5 and the Stage 6 audit added

Two measurements made after this report was first written change the *strategy*,
though not the recommendation above. They are recorded here rather than in a new
report so the decision and its evidence stay in one place.

## A1. A single pooled replication analysis would be a protein-coding analysis

Stage 5 measured retention through the intersection of all seven whole-blood
cohorts' eligible gene universes:

| Biotype | in union of cohorts | in common space | retained |
|---|---|---|---|
| protein-coding | 18,975 | 7,726 | **40.7%** |
| lncRNA | 5,110 | **94** | **1.8%** |
| unannotated | 8,181 | **0** | **0%** |

A pooled analysis over "the transcriptome" would therefore be built from a gene
set that is overwhelmingly protein-coding, while the manuscript's question is
about lncRNAs. One combined result would let protein-coding coverage stand in
for lncRNA evidence.

**Consequence for Stage 6**: three separately reported analytical tracks, each
with its own gene universe and its own correction family — **A protein-coding**
(context and comparison; not evidence about lncRNA biology), **B lncRNA** (the
primary track for the manuscript's question), **C combined** (secondary context
only, never substituted for B). The 94-gene figure is stated wherever a
common-space restriction applies, and 94 genes are never described as the lncRNA
transcriptome.

## A2. Fracture 1 is confirmed unrepairable, and is now quantified

Option 1 predicted that harmonisation would not fix the unnamed-locus fracture.
The Stage 6 audit tested that directly by resolving every Ensembl identifier
against GENCODE v44:

| Cohort | ENSG ids tested | ENSG carrying a GENCODE symbol | ENSG that are unnamed loci |
|---|---|---|---|
| GSE280402 | 2,308 | **4** | 2,248 |
| GSE114192 | 1,010 | **0** | 623 |
| GSE154881 | 428 | **0** | 404 |

Ensembl→symbol resolution recovers **four genes in total**. These rows are not a
naming problem that better mapping can solve: the five symbol-indexed cohorts
genuinely never measured these loci. Fracture 1 is **reportable, not
repairable**, and unnamed loci remain a ≤3-cohort class by construction — which
is why option 4 would delete them wholesale and remains rejected.

## A3. Harmonisation repairs Fracture 2, and the repair is now sized

Genes by number of cohorts measuring them, before and after harmonisation:

| cohorts measuring | raw keys | harmonised | change |
|---|---|---|---|
| 3 | 2,379 | 1,802 | **−577** |
| 7 | 2,941 | 3,076 | **+135** |
| 8 | 7,471 | 7,777 | **+306** |
| distinct genes | 46,963 | 46,295 | −668 |

668 apparent genes collapse into their counterparts and 441 move up to 7–8
cohort coverage — the artefact class that produced six of the manuscript's nine
top-ranked genes.

## A4. A further constraint from Stage 5

A deprecated symbol must **not** be renamed when the cohort's own quantification
also measures the current symbol as a separate feature — merging them folded
`TTLL11-IT1` into `TTLL11` and `USP12-AS2` into `USP12-AS1`. Two rounds of
Stage 5 results were discarded over this. The rule is carried into Stage 6's
canonicaliser with regression tests. Its disclosed cost stands: a collided gene
keeps its deprecated name in that cohort and will not match across cohorts — a
missed match, never a fabricated merge.

## A5. Status of the concordance-weighting change (option 3)

Stage 5 showed how badly an unbenchmarked criterion can mislead: 180/180
in-sample analyses passed a matched random-gene-set null, but only 5/28 survived
a selection-aware null. Option 3's binomial weighting is therefore **computed and
reported as one of four criterion variants in Stage 6, and explicitly not
promoted to the primary analysis there.** Benchmarking it is Stage 7's job
(review item 13). Until benchmarked it is a sensitivity analysis, not a method.

---

## Interim behaviour while awaiting a decision

Stage 6 will be **built to take the replication criterion as a parameter** and will
emit all variants (published criterion; harmonised identifiers; coverage-stratified;
binomial-weighted) so that whichever the author chooses is already computed and the
others serve as the sensitivity analysis the review asks for in item 13. No single
variant will be presented as "the" primary result in manuscript text until the
author confirms. Nothing about the original pipeline or its outputs is modified.
