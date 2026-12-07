# Stage 7 report — positive controls, simulation benchmarking, leave-one-cohort-out

Branch `scientific-revision-medvedeva`. Addresses review items **12** (no
positive control), **13** (replication criterion unbenchmarked) and **14**
(small-cohort instability unquantified).

Pre-specification: [`docs/stage7_design.md`](stage7_design.md), committed before
any Stage 7 code existed (`910dba6`). Every number below is generated from a
committed CSV by `scripts/stage7/summarise_stage7.py` and reproduced in
[`results/revised/stage7/stage7_tables.md`](../results/revised/stage7/stage7_tables.md);
none is hand-typed.

**The purpose is methodological validation, not more significant genes.**

---

## 1. Methods

Stage 7 consumes the committed Stage 2 and Stage 6 outputs. Exactly **one** new
differential-expression contrast was computed — sex, which Stage 2 never ran —
reusing the committed loader, normalisation and Welch's implementation, with
only the label changed. No T2D result was recomputed or modified.

The leave-one-out synthesis is vectorised for speed. That is only safe if it
agrees with the validated implementation, so the full-cohort arm is compared
against committed Stage 6 output: **maximum relative deviation 5 × 10⁻⁶**,
exactly the bound implied by Stage 6's 6-significant-figure storage. It
reproduces the validated code.

---

## 2. Positive controls

### 2.1 The finding that shaped the design

A literature check was run **before** any control was chosen. **No consensus,
broadly replicated single-gene whole-blood T2D transcriptomic signature
exists** — only single-study candidates (ICE2/NHLRC2/RPS24, CLOCK/MARK2,
assorted risk scores) that do not confirm one another. The roadmap's forbidden
substitution (the original manuscript's own unvalidated 5-gene list) was **not**
made.

Two sources survived scrutiny. Both abstracts were retrieved from Europe PMC
and quoted rather than recalled; neither full text could be opened, and that is
disclosed.

| Tier | Control | Evidence |
|---|---|---|
| **PC-T** technical | `XIST` + 8 Y-linked genes | established human biology, independent of any T2D dataset |
| **PC-B** biological, whole blood | 16 neutrophil granule genes | IMI-DIRECT, *Genome Medicine* 2020, PMID 33261667, **2,916 participants (789 T2D), whole blood** |
| **PC-G** biological, PBMC evidence | `TXNIP` | Szpigel et al., *Diabetologia* 2018, PMID 28988346, **PBMC — tissue mismatch** |
| **PC-X** tissue | `HBB, HBA1, HBA2, ALAS2, SLC4A1` | established blood biology |

**This project's own candidates are excluded.** They are outputs of the analysis
under test; using them to validate it would be circular. A test asserts the
exclusion.

### 2.2 PC-T — the machinery works

The sex contrast ran in the 3 cohorts with sex metadata (GSE153315 n=30,
GSE181143 n=70, GSE184050 n=58). The other four have **no sex annotation at
all** and are recorded as skipped. Scores pass through the same synthesis every
T2D result uses. log2FC is **male − female**:

| Gene | expected | k | fixed-effect log2FC [95% CI] | *p* | concordance |
|---|---|---|---|---|---|
| XIST | female-high | 2 | **−8.97** [−10.04, −7.90] | 1.3 × 10⁻⁶⁰ | 1.00 |
| UTY | male-high | 3 | **+8.71** [+8.48, +8.94] | < 10⁻³⁰⁰ | 1.00 |
| DDX3Y | male-high | 3 | +8.47 [+8.23, +8.71] | < 10⁻³⁰⁰ | 1.00 |
| KDM5D | male-high | 3 | +8.44 [+8.29, +8.59] | < 10⁻³⁰⁰ | 1.00 |
| USP9Y | male-high | 3 | +8.40 [+8.20, +8.60] | < 10⁻³⁰⁰ | 1.00 |
| RPS4Y1 | male-high | 3 | +8.28 [+7.92, +8.65] | < 10⁻³⁰⁰ | 1.00 |
| TXLNGY | male-high | 2 | +7.83 [+7.58, +8.08] | < 10⁻³⁰⁰ | 1.00 |
| EIF1AY | male-high | 3 | +6.47 [+6.02, +6.91] | 7.1 × 10⁻¹⁷⁷ | 1.00 |
| NLGN4Y | male-high | 1 | +2.17 [+1.57, +2.77] | 1.5 × 10⁻¹² | 1.00 |

**All nine recover with the correct direction and unanimous concordance.** The
normalisation, the DE, the SE derived from the test statistic, the
inverse-variance pooling and the concordance machinery all work.

**This says nothing about T2D biology** and is not offered as if it did.

One calibration point worth carrying forward: the Y-linked genes have *I²* of
94–99%. **Enormous heterogeneity coexists with a completely unambiguous, real
effect** — because cohorts differ in detection scale, not in direction. High
*I²* alone therefore does not refute a finding, and low *I²* alone does not
establish one.

### 2.3 PC-B — recovered at set level, not gene by gene

15 of 16 neutrophil granule genes are evaluable (`DEFA1` falls below the
3-cohort threshold). Individually, **only CAMP and MMP8 reach BH < 0.05**.

As a set, the picture is different:

| Method | genes | positive | negative | concordance | direction | background positive | random sets with perfect agreement |
|---|---|---|---|---|---|---|---|
| Welch's | 15 | **15** | 0 | 1.00 | up in T2D | 48.7% | **0 / 2,000** |
| DESeq2 | 14 | **14** | 0 | 1.00 | up in T2D | 51.0% | 0 / 2,000 |
| edgeR | 14 | **14** | 0 | 1.00 | up in T2D | 49.9% | 0 / 2,000 |
| limma-voom | 14 | 13 | 1 | 0.93 | up in T2D | 51.3% | 0 / 2,000 |

**The externally established whole-blood T2D signal is recovered**, in the
direction *up in T2D* — and the direction was **measured, not assumed**, because
the retrieved abstract names the association without its sign.

Three honest qualifications:

1. **The naive binomial p (1.2 × 10⁻⁴) assumes independence, which co-expressed
   granule genes violate.** The matched random-set control (0 of 2,000) is the
   better comparison, and it is *itself* optimistic because random sets are less
   correlated than a real module. **The coordinated shift is the finding, not
   the p-value.**
2. The per-gene effects are **+0.27 to +0.75 log2FC** — the range where this
   study's power is poor. A clear set-level signal with mostly non-significant
   single genes is exactly what the power analysis predicts.
3. Set-level recovery does **not** validate the per-gene candidate list.

### 2.4 PC-G — TXNIP is not recovered

Fixed effect **−0.088** (slightly *down*, opposite to the expected direction),
padj **0.405**, *I²* 82%, concordance 0.67.

This is reported as a failure. Per the pre-specified interpretation rules it is
**ambiguous between** inadequate power, cell-composition confounding, treatment
(TXNIP is glucose-induced, and glucose-lowering therapy would attenuate it —
a hypothesis, not a finding), cohort heterogeneity, the **PBMC-versus-whole-blood
tissue mismatch** in its evidence base, and genuine absence. **It does not on
its own invalidate the pipeline**, which PC-T and PC-B show is working, and it
does not establish that the biology is absent.

---

## 3. Simulation benchmarking

**2,000 genes × 1,000 replicates per scenario** (exceeding the 200 the design
targeted; the realised count is reported), all seeds derived from master seed
20261113. The simulator preserves the **real** structure: actual group sizes,
each cohort's own empirical SE distribution, the real coverage distribution, and
the real biotype imbalance (lncRNAs 39.6% at 3 cohorts, protein-coding 58.4% at
7).

### 3.1 A limitation of the simulation, stated before its results

The simulated sensitivities are **not comparable** to the Stage 7a per-cohort
power figures, and must not be read as contradicting them. The power analysis
asked about **one cohort at a genome-wide threshold**; the simulation asks about
**a 7-cohort meta-analysis at BH 0.05 over 2,000 genes**. The simulation is also
optimistic in absolute terms: scenarios B/E/F impose a constant effect with no
between-cohort heterogeneity, whereas the real data show *I²* of 50–90%
routinely. **The simulation's value is the relative comparison between criteria,
not its absolute sensitivity numbers.**

### 3.2 Under clean conditions every criterion controls FDR

| Scenario | criterion | FDR | sensitivity [95% MC] |
|---|---|---|---|
| **A complete null** | all five | — (0 true positives) | FPR 2.6 × 10⁻⁵ to 1.3 × 10⁻⁴ |
| **E small, 1.20×** | FE global | 0.046 | **0.837** [0.775, 0.888] |
| | V1/V2 Stouffer | 0.045 | 0.765 [0.698, 0.825] |
| | V4 + concordance | 0.040 | **0.221** [0.166, 0.285] |
| **B shared, 1.36×** | FE global | 0.045 | 0.976 |
| | V4 + concordance | 0.026 | **0.397** |
| **F larger, 1.60×** | FE global | 0.044 | 0.996 |
| | V4 + concordance | 0.019 | **0.539** |

Two structural costs are visible under the complete null:

- **Stratifying BH quadruples the family-wise error rate**, from 0.051 (global)
  to 0.219 (stratified), because five separate BH families each get their own
  chance of a false positive. FDR is unaffected; FWER is not.
- **The concordance gate roughly halves sensitivity at every effect size** in
  exchange for a modest FDR improvement.

### 3.3 Under cohort-specific confounding, everything except the gate breaks

This is the decisive scenario, because it is the condition these cohorts are
demonstrably in — Stage 6 showed that pooling them without correction yields 723
significant genes while modelling cohort as a fixed effect yields **zero**.

| Criterion | FPR | **empirical FDR** | sensitivity | PPV |
|---|---|---|---|---|
| FE global | 0.205 | **0.579** | 0.973 | 0.421 |
| FE stratum | 0.205 | **0.580** | 0.972 | 0.420 |
| V1/V2 Stouffer global | 0.120 | **0.414** | 0.961 | 0.586 |
| V3 Stouffer stratum | 0.121 | **0.416** | 0.961 | 0.584 |
| **V4 + concordance gate** | **0.008** | **0.142** | 0.358 | **0.858** |

**Fixed-effect synthesis — Stage 6's primary method — returns 58% false
discoveries under confounding.** Stouffer returns 41%. Requiring directional
agreement cuts that to 14%, at the cost of losing two-thirds of true signals.

### 3.4 The concordance gate's structural bias

| Criterion | sens. 3 cohorts | sens. 7 cohorts | sens. protein-coding | sens. lncRNA |
|---|---|---|---|---|
| FE global | 0.830 | 0.998 | 0.981 | 0.913 |
| V3 Stouffer stratum | 0.779 | 0.995 | 0.972 | 0.884 |
| **V4 + concordance** | **0.000** | 0.505 | 0.417 | **0.128** |

**A concordance gate at α = 0.05 cannot declare any gene below 6 cohorts**, because
6-of-6 agreement (p = 0.03125) is the smallest attainable post-hoc probability
that clears 0.05. At 3 cohorts its sensitivity is exactly **zero** — not low,
zero, by construction.

**745 of the 984 evaluable lncRNAs (75.7%) sit below 6 cohorts.** The gate is
therefore structurally blind to three-quarters of the lncRNA track, and its
measured lncRNA sensitivity (0.128) is **3.3× worse** than its protein-coding
sensitivity (0.417). For a study about lncRNAs this is not a neutral trade.

### 3.5 Other scenarios

- **C partial replication** — all criteria detect it at reduced sensitivity
  (0.46–0.49) with a pooled-effect bias of **−0.249**, correctly reflecting that
  the pooled estimate averages real effects with true zeros. V4 is nearly blind
  (0.038).
- **D opposing effects** — V4's FDR *rises* to 0.26 and PPV falls to 0.73, worse
  than the alternatives. A concordance gate cannot describe genuinely
  heterogeneous biology; it answers a different question.
- **H identifier fragmentation** — splitting one true gene across two vintages
  costs coverage and sensitivity; harmonising restores both. Fragmentation does
  **not** inflate false positives, so the Stage 3/6 identifier work prevents
  *loss* of replication rather than fabricating it.
- **I selection bias** — with the truth set to the **complete null**, selecting
  the strongest genes and then evaluating replication on the same data produces
  apparent consistency where none exists. Every call in that scenario is a false
  positive by construction. This is the simulated form of the circularity the
  Stage 6 quality-selected re-analysis exhibited.

### 3.6 Decision on the replication criterion

The design document permitted four outcomes and did not require a winner.

**The conclusion is option 3: retain multiple criteria as complementary
sensitivity analyses — and additionally, option 4 applies to the lncRNA track.**

Reasoning, stated against the evidence rather than preference:

1. **No criterion dominates.** Fixed-effect synthesis has the best sensitivity
   and acceptable FDR under clean conditions, and the *worst* FDR (0.58) under
   confounding. The concordance gate is the only arm that survives confounding,
   and it is structurally blind below 6 cohorts.
2. **These cohorts are in the confounded regime**, not the clean one. The
   simulation's clean-condition rankings are therefore the less relevant half of
   the result.
3. **The binomial concordance weighting is partially justified — but not as a
   primary criterion, and not at all for the lncRNA track.** It demonstrably
   improves false-positive control where it matters most (FDR 0.58 → 0.14,
   PPV 0.42 → 0.86). It demonstrably introduces a severe, measurable biotype
   bias (3.3× against lncRNAs) and zero sensitivity at the coverage where most
   lncRNAs live. Both are now measured facts rather than intuitions.
4. **For the lncRNA track specifically, the available cohort structure does not
   support a reliable single replication criterion.** Three-quarters of
   evaluable lncRNAs cannot be assessed by a directional-replication rule at
   all, and the alternatives return 41–58% false discoveries under the
   confounding these data exhibit.

**Recommended reporting**: the fixed-effect estimate with its CI *and* the
directional-concordance result, side by side, with the concordance column read
as a robustness flag rather than a filter — which is what Stage 6 already does.
No criterion is promoted to primary on the strength of producing more findings.

---

## 4. Leave-one-cohort-out

Stability classes were fixed in the design document **before** any leave-one-out
result existed.

### 4.1 Nothing is highly stable

| Track | cohort-dependent | moderately stable | **highly stable** |
|---|---|---|---|
| protein-coding | 31 | 82 | **0** |
| other | 25 | 13 | **0** |
| **lncRNA** | 5 | **1** | **0** |

**Not one gene in any track is significant in the full analysis and in all seven
leave-one-out analyses with a stable effect size.** The strongest class reached
is "moderately stable" (≥ 5 of 7).

**The lncRNA track is markedly less stable than the protein-coding track**: 1
moderately stable lncRNA against 82 protein-coding.

### 4.2 Removing one cohort can change almost everything

Unadjusted model, significant-gene counts and overlap with the full analysis:

| Dropped | method | sig. full | sig. after | lost | gained | Jaccard | Spearman of ranking |
|---|---|---|---|---|---|---|---|
| **GSE221521** | DESeq2 | 60 | **726** | 10 | 676 | **0.068** | 0.48 |
| | Welch's | 61 | 580 | 2 | 521 | 0.101 | 0.68 |
| **GSE114192** | DESeq2 | 56 | 50 | 36 | 30 | **0.233** | **0.22** |
| | Welch's | 66 | 26 | 52 | 12 | 0.180 | 0.32 |
| GSE181143 | DESeq2 | 54 | 54 | 23 | 23 | 0.403 | 0.76 |
| GSE154881 | limma-voom | 29 | 7 | 22 | 0 | 0.241 | 0.91 |
| GSE280402 | DESeq2 | 48 | 52 | 19 | 23 | 0.409 | 0.92 |
| GSE153315 | DESeq2 | 45 | 49 | 4 | 8 | 0.774 | 0.96 |
| **GSE184050** | DESeq2/edgeR/limma-voom | 64/50/32 | **unchanged** | 0 | 0 | **1.000** | **1.00** |
| | **Welch's** | 69 | **210** | 19 | 160 | 0.218 | 0.65 |

Two results stand out.

**Removing GSE221521 — 124 samples, the largest *case* group at 74 T2D, and
the most influential cohort under leave-one-out — increases the
significant-gene count roughly tenfold and replaces almost the entire list**

> **Correction, 2026-11-14 (deviation B35).** This paragraph originally read
> "the largest cohort (124 samples)". GSE181143 is larger, at 130 samples
> (55 T2D / 75 control). GSE221521 has the largest case group and is the most
> influential cohort — named as most influential for 87 of the significant
> rows, more than any other — so the finding is unaffected; only the
> parenthetical justification was wrong. No result file is altered.
(Jaccard 0.05–0.10, 15–22% of genes change sign). The largest cohort acts as a
brake: its estimates disagree with the others often enough that including it
suppresses significance elsewhere. A candidate list that changes this much on
one removal is not a stable candidate list.

**Removing GSE114192 reorders the results more than any other** (Spearman
0.22–0.32; 26–31% sign changes). It is also one of the two cohorts with **no sex
or age metadata**, so its contribution cannot be checked for demographic
confounding.

### 4.3 GSE184050 — the ambiguous-tissue cohort

**For DESeq2, edgeR and limma-voom its removal changes nothing at all**:
identical significant-gene counts, Jaccard 1.000, Spearman 1.000, zero sign
changes, zero change in *I²*. Those three methods never used it, because it has
no raw counts.

**For Welch's it matters a great deal**: 19 genes lost, **160 gained**, Jaccard
0.218. Stage 6's observation that removing GSE184050 *raises* protein-coding
significance (186 → 325 rows) is therefore attributable **entirely to Welch's**.

GSE184050 is also the single most influential cohort for several tracked
candidates, including **GABPB1-AS1**.

So: GSE184050 does not materially influence the count-based primary results, and
does materially influence the Welch's results and at least one headline
candidate. Both halves are reported.

---

## 5. Candidate stability

Best method per gene, unadjusted model. **Appearing here is not evidence of
biological importance.**

| Gene | track | k | fixed effect | padj | LOO significant | class | most influential |
|---|---|---|---|---|---|---|---|
| **GABPB1-AS1** | lncRNA | 6 | +0.257 | 0.030 | **2 / 7** | **cohort-dependent** | GSE184050 |
| **ZBED3** | protein-coding | 7 | −0.245 | 0.0501 | 3 / 7 | inconclusive | GSE221521 |
| DIAPH1 | protein-coding | 5 | −0.207 | 0.0037 | **6 / 7** | moderately stable | GSE114192 |
| GIMAP7 | protein-coding | 6 | +0.332 | 0.014 | **6 / 7** | moderately stable | GSE114192 |
| MCTS1 | protein-coding | 5 | +0.308 | 0.0007 | 6 / 7 | moderately stable | GSE114192 |
| CRISP3 | protein-coding | 5 | +0.701 | 0.0037 | 6 / 7 | moderately stable | GSE114192 |
| RTL10 | protein-coding | 6 | −0.149 | 0.023 | 6 / 7 | moderately stable | GSE114192 |
| BAIAP2-DT | lncRNA | 7 | −0.252 | 0.0013 | 6 / 7 | moderately stable | GSE154881 |
| SMDT1 | protein-coding | 4 | +0.349 | 0.0062 | 6 / 7 | moderately stable | GSE114192 |
| HBD | protein-coding | 4 | +0.981 | 0.0008 | 6 / 7 | moderately stable | GSE114192 |
| CD248 | protein-coding | 6 | −0.519 | 0.0064 | 5 / 7 | moderately stable | GSE184050 |
| ADGRG1 | protein-coding | 4 | −0.397 | 0.0074 | 5 / 7 | moderately stable | GSE221521 |
| ANKRD18A | protein-coding | 3 | +0.730 | 5.5e-05 | 4 / 7 | **inconclusive** | GSE221521 |
| LGALS9C | protein-coding | 3 | −1.555 | 3.1e-07 | 4 / 7 | **inconclusive** | GSE221521 |
| H1-5 | protein-coding | 3 | −0.495 | 0.0046 | 4 / 7 | **inconclusive** | GSE221521 |
| SNHG19 | lncRNA | 3 | −0.380 | 0.027 | 3 / 7 | **inconclusive** | GSE280402 |
| TXNIP | protein-coding | 6 | −0.088 | 0.408 | 1 / 7 | inconclusive | GSE221521 |
| LINC02044 | — | — | — | — | — | not evaluable | — |

### 5.1 GABPB1-AS1 does not survive

Stage 6 reported GABPB1-AS1 as the one original candidate that survived: positive
in all seven cohorts that measure it, *I²* 0–10%, significant under three
methods. **It is significant in only 2 of 7 leave-one-out analyses**, and its
most influential cohort is GSE184050 — the one with the ambiguous tissue
annotation.

That is a material correction to the Stage 6 narrative, and it is stated as one.
Consistency of direction across cohorts and robustness to cohort removal are
different properties; GABPB1-AS1 has the first and not the second.

### 5.2 The 3-cohort genes cannot be assessed at all

ANKRD18A, LGALS9C, H1-5 and SNHG19 have the smallest p-values in the candidate
set — LGALS9C's padj is 3.1 × 10⁻⁷ — and **every one is inconclusive**. A
3-cohort gene disappears from any leave-one-out analysis that removes a
contributing cohort, because it falls below the 3-cohort minimum. It is
evaluable in only 4 of 7 removals, and those are the 4 that do not touch it.

An earlier version of the classifier scored these as "highly stable" on 4 of 7.
That was wrong, and was corrected: they were never tested against the removals
that matter. **Low-coverage genes cannot be shown stable to cohort removal, by
construction** — and because lncRNAs are concentrated at low coverage, this
falls hardest on the track the manuscript is about.

---

## 6. Integrated interpretation

**1. Can the analysis recover independently established positive controls?**
Yes for the machinery (PC-T, decisively) and yes at set level for the one
well-powered external whole-blood T2D finding (PC-B). No for TXNIP, whose
evidence base is PBMC and whose effect here is near zero.

**2. Which criterion controls false positives most reliably?** Under clean
conditions all five are equivalent on FDR. Under cohort-specific confounding —
the regime these cohorts are in — only the concordance-gated criterion holds
(FDR 0.14 against 0.41–0.58).

**3. Does binomial concordance weighting improve performance?** Partially, and
at a measured cost. It improves FDR and PPV under confounding; it halves
sensitivity under clean conditions, is blind below 6 cohorts, and penalises
lncRNAs 3.3-fold. **Justified as a reported robustness column, not as a primary
filter, and not for the lncRNA track.**

**4. How sensitive are findings to individual cohorts?** Severely. Removing the
largest cohort multiplies the discovery count tenfold and replaces 90% of the
list. No gene in any track is highly stable.

**5. Are lncRNA results more unstable than protein-coding?** Yes — 1 moderately
stable lncRNA against 82 protein-coding, and three-quarters of evaluable lncRNAs
sit at coverage where stability cannot be assessed.

**6. Does GABPB1-AS1 survive?** No. 2 of 7.

**7. Does ZBED3 remain stable?** No. 3 of 7, and it was already borderline
(padj 0.0501).

**8. Does GSE184050 materially influence any primary conclusion?** Not for the
three count-based methods (literally zero change). Yes for Welch's, and yes for
GABPB1-AS1.

**9. Are the negative meta-analysis findings robust?** **Yes — more robust than
the positive ones.** Nothing in Stage 7 overturns the central Stage 5/6
conclusions: no signature transfers, cross-cohort overlap is near zero, and no
gene reaches significance under the published criterion in any variant. The
instability found here acts almost entirely *against* the positive candidates.

### 6.1 Methodological versus biological validation

PC-T validates the **machinery**. PC-B shows the framework can detect a real,
externally established T2D whole-blood signal **at set level**. Neither
validates the per-gene candidate list, and neither is biological validation of
any specific gene. **Leave-one-out stability is not independent external
replication** — it reuses the same samples, and measures only whether a result
rests on one cohort.

---

## 7. Limitations

- **The simulation is optimistic**: constant effects, no between-cohort
  heterogeneity in the main scenarios, and a 7-cohort meta-analysis at BH 0.05
  rather than a single cohort at a genome-wide threshold. Its absolute
  sensitivities are not comparable to the Stage 7a power figures.
- **PC-T rests on 3 of 7 cohorts**; four have no sex annotation.
- **PC-B's set-level p assumes independence** that co-expressed genes violate;
  the random-set control is itself optimistic.
- **Neither positive-control full text could be opened** — abstracts only.
- **No positive control existed for lncRNAs at all.** The framework's ability to
  recover a *known lncRNA* T2D signal is therefore **untested**, because no such
  independently established signal was found.
- **3-cohort genes cannot be assessed for cohort-dependence**, which
  disproportionately affects lncRNAs.
- **A low false-positive rate does not imply adequate power**, and nothing here
  improves the power ceiling: 0.048 at 1.20-fold.
- **A non-significant result does not establish biological absence.**
- The 94 lncRNAs measurable in all seven cohorts are **not** the lncRNA
  transcriptome, and the unnamed-locus class remains structurally
  under-evaluated because the symbol-indexed cohorts never measured it.

---

## 8. Reproducibility

```bash
Rscript  scripts/stage7/sex_contrast_de.R        # the one new DE contrast
python3  scripts/stage7/positive_controls.py     # PC-T / PC-B / PC-G / PC-X
python3  scripts/stage7/simulation_params.py     # real structure -> parameters
python3  scripts/stage7/simulate_criteria.py --genes 2000 --reps 1000
python3  scripts/stage7/leave_one_out.py         # LOCO + stability classes
python3  scripts/stage7/summarise_stage7.py      # tables
python3  scripts/stage7/make_figures_stage7.py   # figures
python3  tests/test_stage7.py                    # 45 assertions
```

Master seed 20261113; every simulation seed derives from it, so any replicate
regenerates exactly (asserted in the tests). Software as Stage 6, plus the
committed Stage 2/6 inputs listed in each script's header.
