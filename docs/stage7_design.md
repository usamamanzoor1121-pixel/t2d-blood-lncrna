# Stage 7 design — positive controls, simulation benchmarking, leave-one-cohort-out

Branch `scientific-revision-medvedeva`. Written **before** implementation, per
[`docs/revision_protocol.md`](revision_protocol.md) §A3. Not edited after
results exist; changes are recorded as deviations in Part B of the protocol.

Addresses review items **12** (no positive control), **13** (replication
criterion unbenchmarked) and **14** (small-cohort instability unquantified).

**The objective is methodological validation, not additional significant
genes.** Stage 7 asks whether the framework built in Stages 2–6 can be trusted,
using inputs those stages already committed. No differential expression is
recomputed except for one new contrast that does not exist in Stage 2 (§1.3).

---

## 1. Positive controls

### 1.1 The honest finding that shapes this section

A literature check was run **before** any control was chosen. **No consensus,
broadly replicated single-gene whole-blood T2D transcriptomic signature
exists.** What exists is a scatter of candidate signatures from individual
studies — ICE2/NHLRC2/RPS24, CLOCK/MARK2, assorted transcriptional risk scores —
each from one study, not mutually replicated, and not confirmed by each other.

This is exactly the situation `docs/implementation_roadmap.md` anticipated:
*"if none is found that meets the review's own bar, document that explicitly
rather than substituting Tkachenko et al.'s own (not independently validated)
5-gene list."* That substitution is not made.

Two sources survived scrutiny and are used, with their limitations stated:

| Source | What it establishes | Tissue | Scale | Verification |
|---|---|---|---|---|
| Gudmundsdottir et al., *Genome Medicine* 2020, doi 10.1186/s13073-020-00806-6, PMID 33261667 (IMI-DIRECT) | the whole-blood co-expression module with **the strongest association to T2D status** is one of **neutrophil granule protein** genes | **whole blood** | **2,916 participants (789 T2D)** | abstract retrieved and read via Europe PMC |
| Szpigel et al., *Diabetologia* 2018, doi 10.1007/s00125-017-4462-5, PMID 28988346 | **TXNIP expression increased** in T2D, correlated with blood glucose | **PBMC** | small clinical study | abstract retrieved and read via Europe PMC |

Neither full text could be opened (paywalled); both abstracts were retrieved
directly from Europe PMC and are quoted rather than recalled. **Direction is
asserted only for TXNIP**, where the source states it. For the neutrophil
module the retrieved abstract names the association but not its sign, so
direction there is **measured and reported, never assumed**.

### 1.2 Four tiers, not interchangeable

**PC-T — technical / machinery control: sex-differential genes.**
`XIST` (higher in females) and the Y-linked `RPS4Y1, DDX3Y, KDM5D, UTY,
EIF1AY, USP9Y, TXLNGY, NLGN4Y` (expressed essentially only in males). These are
the largest and least ambiguous expression differences in human blood. They test
the **machinery** — normalisation, DE, the derived standard error,
inverse-variance pooling, concordance — and nothing about T2D. If the framework
cannot recover these, no other result from it can be trusted.
Available in the 3 cohorts with sex metadata: GSE153315 (30), GSE181143 (70 of
130), GSE184050 (58).

**PC-B — biological T2D control, whole blood: neutrophil granule genes.**
`DEFA1, DEFA1B, DEFA3, DEFA4, ELANE, MPO, LTF, CAMP, LCN2, CEACAM8, BPI, CTSG,
PRTN3, OLFM4, MMP8, MMP9` — the canonical members of the gene class IMI-DIRECT
identified, fixed **before** looking at their values here. Evaluated as a
**set** (coordinated shift), matching the module-level form of the external
evidence; individual genes are reported, but the set is the control.

**PC-G — biological T2D control, single gene, tissue-mismatched: `TXNIP`.**
Expected **up** in T2D. The independent evidence is **PBMC** while the primary
analysis is whole blood — a disclosed mismatch, not a silent one.

**PC-X — tissue control: haemoglobin and erythroid genes** `HBB, HBA1, HBA2,
ALAS2, SLC4A1`. These should differ enormously between whole blood and PBMC.
They validate the **tissue decision itself** (GSE185011 excluded as PBMC)
rather than any T2D claim.

**Not positive controls: this project's own candidates.** GABPB1-AS1, ZBED3,
DIAPH1, GIMAP7 and the rest are *exploratory outputs of the analysis under
test*. Using them to validate that analysis would be circular. They appear in
Stage 7 only in the leave-one-out stability section (§3).

### 1.3 The one new computation

Stage 2 never ran a **sex** contrast — only T2D vs Control. PC-T therefore
requires one new DE run. It reuses the committed, validated
`scripts/lib/cohort_io.R` loader and the same Welch's implementation Stage 2
used (`tests/test_welch_equivalence.R` validates it to 1e-8), applied to the sex
label on the subset of samples carrying sex metadata. **No T2D result is
recomputed or modified.**

### 1.4 What a positive-control outcome does and does not mean

Fixed before seeing results:

- PC-T recovered → the **machinery** works. It says nothing about T2D biology.
- PC-T **not** recovered → the framework is broken, and every Stage 2–6 result
  is in doubt.
- PC-B or PC-G recovered → the framework can detect a real T2D blood signal of
  that size in these cohorts.
- PC-B or PC-G **not** recovered → **ambiguous between** inadequate power (0.048
  at 1.20-fold), cell-composition confounding, treatment effects, cohort
  heterogeneity, assay coverage, tissue mismatch, and genuine absence. It does
  **not** on its own prove the pipeline invalid, and it does **not** prove the
  biology absent.

---

## 2. Simulation benchmarking of the replication criteria

### 2.1 What is benchmarked

The four Stage 6 criterion variants:

| | Criterion |
|---|---|
| **V1** | published: Stouffer √n + linear concordance discount, raw identifiers |
| **V2** | V1 + identifier harmonisation |
| **V3** | V2 + coverage stratification |
| **V4** | V3 + binomial replication weight |

Plus, as reference points, the two synthesis methods Stage 6 added:
**fixed-effect inverse-variance** and **directional concordance with the exact
binomial null**.

**V4 remains a sensitivity variant unless this benchmarking shows a defensible
improvement.** A criterion is never promoted for producing more discoveries.

### 2.2 Structure: the real cohorts, not idealised ones

Every replicate preserves the **observed structure** rather than seven
identical cohorts:

- the **actual** seven whole-blood group sizes (74/50, 55/75, 52/36, 25/33,
  20/10, 8/8, 5/5);
- per-cohort standard errors drawn from each cohort's **own empirical SE
  distribution**, taken from the committed `de_long.csv.gz`;
- the **observed** coverage distribution — genes measured in 3, 4, 5, 6 or 7
  cohorts in their real proportions;
- the **observed biotype imbalance** — protein-coding and lncRNA genes drawn
  from their own coverage distributions, so lncRNAs are correctly concentrated
  at low coverage (984 at ≥3, 94 at all seven).

Parameters are written to a table before the scenarios run.

### 2.3 Scenarios

| | Scenario | Construction |
|---|---|---|
| **A** | complete null | true effect 0 in every cohort |
| **B** | shared true effect | one common effect in all contributing cohorts |
| **C** | partial replication | true effect in a subset only, exactly 0 in the rest |
| **D** | opposing effects | +δ in some cohorts, −δ in others |
| **E** | small effects | δ in the 1.20-fold region where power is 0.048 |
| **F** | moderate / larger effects | δ at 1.36-fold (power 0.678) and above |
| **G** | unequal coverage | coverage from the real distribution (always on; isolated here) |
| **H** | identifier fragmentation | one true gene split across two identifiers in a subset of cohorts, scored with and without harmonisation |
| **I** | selection bias | select the top genes on simulated data, then evaluate replication on the same data |
| **J** | cohort-specific confounding | a per-cohort offset unrelated to the shared effect, added to every gene in that cohort |

### 2.4 Metrics, all reported

False-positive rate; family-wise error; empirical FDR; sensitivity;
specificity; PPV; NPV; calibration (observed vs nominal rejection under the
null); ranking performance (AUC, and Spearman of rank against true effect);
bias in the pooled effect estimate — each **also stratified by coverage and by
biotype**. Monte-Carlo uncertainty is reported as a 95% interval across
replicates. **No single favourable metric is reported alone.**

### 2.5 Replicates and seeds

Target **2,000 genes × 200 replicates per scenario**, all seeds derived
deterministically from one master seed so any result regenerates exactly. If the
full grid proves too slow on this machine, the **realised** counts are reported,
not quietly reduced.

### 2.6 Decision rule, fixed in advance

Exactly one of:

1. retain the existing primary criterion;
2. adopt a revised criterion;
3. retain several as complementary sensitivity analyses;
4. **conclude that this cohort structure does not support a reliable single
   replication criterion.**

Option 4 is permitted and expected to be possible. **A winner is not forced.**

---

## 3. Leave-one-cohort-out

### 3.1 Procedure

For each of the 7 whole-blood cohorts: drop it, recompute the meta-analysis
from the committed per-cohort estimates (**no DE recomputation**), compare with
the full result. Repeated across all three tracks and every eligible DE method.
GSE185011 stays separate as PBMC throughout.

### 3.2 Stability classes, defined before results

Per gene, against the full-analysis result:

| Class | Definition |
|---|---|
| **Highly stable** | significant in the full analysis **and** in **all 7** leave-one-out analyses, no sign change, pooled effect within **±25%** of the full estimate in every one |
| **Moderately stable** | significant in the full analysis and in **≥ 5 of 7**, no sign change |
| **Cohort-dependent** | significant in the full analysis but in **< 5 of 7**, or any sign change |
| **Inconclusive** | not significant in the full analysis, or fewer than 3 contributing cohorts after removal |

The ±25% and 5-of-7 thresholds are set **here, before any leave-one-out result
is computed**, and are not revised afterwards.

### 3.3 Metrics

Change in pooled effect, SE, CI width, *I²* and adjusted p; Spearman rank
correlation of the full against each reduced ranking; candidate-set overlap
(Jaccard); directional stability; and the count of genes gaining or losing
significance on each removal.

### 3.4 GSE184050

Its tissue annotation is ambiguous ("peripheral blood"). Its removal is reported
explicitly for every primary result — effects, p, adjusted p, rankings,
concordance, heterogeneity, candidate status — whether or not the result
survives. Stage 6 already found that removing it **raises** protein-coding
significance from 186 to 325 rows; that is followed up here per gene rather than
left as a headline.

### 3.5 Candidates tracked individually

GABPB1-AS1, ZBED3, LINC02044, DIAPH1, GIMAP7, ANKRD18A, LGALS9C, MCTS1, plus
every gene Stage 6 reported significant under ≥2 methods. Each is reported with
coverage, direction, effect, uncertainty and stability class. **Appearing in
this list is not evidence of biological importance.**

---

## 4. Reporting rules carried into Stage 7

Fixed here, mandatory throughout:

- a positive control that fails does **not** automatically invalidate the pipeline;
- a positive control that succeeds does **not** validate every component;
- a stable candidate is **not** a validated biomarker;
- leave-one-out stability is **not** independent external replication — it reuses
  the same samples;
- a low false-positive rate does **not** imply adequate power;
- a criterion yielding more discoveries is **not** thereby better;
- a non-significant result does **not** establish biological absence.

The lncRNA limitations stand and are restated wherever lncRNA results appear:
**984 lncRNAs evaluable at ≥3 cohorts, 94 at all seven**, and the unnamed-locus
class is structurally under-evaluated because the symbol-indexed cohorts never
measured it. **No result is generalised from those 94 to the lncRNA
transcriptome.**
