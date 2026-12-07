# Stage 5 report — Hobotnica signature-quality evaluation

Branch `scientific-revision-medvedeva`. Addresses Phase 3 of Dr. Medvedeva's
review (Hobotnica-based signature quality selection) and the assignment's
central question: *whether any gene signature demonstrates reproducible,
statistically defensible discriminatory performance across independent cohorts.*

Plan and pre-specified choices: [`docs/stage5_execution_plan.md`](stage5_execution_plan.md),
written before implementation. Every number in the results sections is generated
by `scripts/hobotnica/summarise_stage5.py` from a committed CSV and reproduced in
[`results/revised/hobotnica/stage5_tables.md`](../results/revised/hobotnica/stage5_tables.md);
none is hand-typed.

---

## 1. Methods and statistical definitions

### 1.1 The published implementation, used unmodified

Every H-score is computed by `Hobotnica::Hobotnica()` from
`lab-medvedeva/Hobotnica-main`, pinned at commit
`6e2941ec7225a390c3985c40b7a3fb5b47279f18` with both source files
checksum-verified (`scripts/setup/install_hobotnica.sh`). Nothing in this stage
reimplements the algorithm. The package is fetched at install time rather than
vendored, because its `DESCRIPTION` declares MIT while its `LICENSE` file is
GPL-2; that inconsistency is recorded, not resolved by redistribution.

The algorithm takes a sample-by-sample distance matrix and a label vector,
converts distances to ranks, and normalises the within-class rank sum against its
attainable minimum and maximum.

### 1.2 Calibration — the single most important fact for reading this report

`tests/test_hobotnica_reference.R` validates the installation and establishes
how the score actually behaves:

| Check | Result |
|---|---|
| Package's own documented iris example | H = 0.9397 (reproduces) |
| Two far-separated tight clusters | H = 1.000 |
| **400 random annotations on a noise matrix** | **mean H = 0.50098, sd 0.0165** |
| Invariance to class-label names | holds |
| Invariance to consistent sample reordering | holds |
| Invariance to group-size imbalance | **does not hold** |

**A chance-level H-score is ≈ 0.50, not 0.** The package README states the score
is "close to null when the annotation is random", which does not describe its own
code: with N sample pairs and M within-class pairs the normalisation gives
E[H] = 1 − (N−M)/(2N−2M) = 0.5 under a random annotation, confirmed empirically
above. Consequently **no H-score anywhere in this report is compared to 0**, and
an unqualified claim that "H = 0.6 shows separation" would be badly wrong.

Because H depends on group sizes through M, scores are compared only *within* a
cohort, and always against a matched empirical null.

### 1.3 Defects in the reference implementation

Documented, and not depended upon. All three are unexported, so the public API is
unaffected:

- `Hobot_distr()` calls `Hobotnica(...)$total` on what is now a bare numeric and
  would error if reached.
- `Hobot_pval()` returns `mean(null <= observed)` — the *complement* of a
  p-value — with no finite-sample correction.
- `GenerateDistributionByPermutations()` validates `length(signature)` although it
  has no `signature` argument; it survives only because `methods::signature`
  exists as a function, making `length()` return 1.

The exported `GenerateRandomSignatures()` and
`GenerateDistributionByPermutations()` are also not used, for reasons given in
§1.6.

### 1.4 Distance and scoring

- Expression is normalised exactly as in Stage 2 (median-of-ratios then
  log2(x+1) for count cohorts; log2(x+1) only for the already-normalised ones),
  and restricted to **Stage 2's own filtered gene universe**. That restriction is
  not cosmetic: median-of-ratios size factors depend on which genes inform them,
  so using Stage 2's universe makes the expression object scored here
  bit-identical to the one that produced the signatures being scored — asserted
  at a maximum deviation of 5 × 10⁻¹⁵, against r = 0.9996 and up to 0.26 log2
  units of deviation without it.
- **Primary distance: Euclidean on per-gene z-scored expression**, z-scoring
  computed once on the full matrix so it cannot depend on which genes a signature
  selects. Rationale: unscaled Euclidean on log2 expression is dominated by the
  few highest-variance genes, which would make H a function of signature
  composition rather than separation.
- **Sensitivity**: the cross-cohort analysis is repeated under 1 − Spearman
  correlation distance, so the central result is tested against the metric
  choice rather than asserted to be independent of it.

### 1.5 Signature construction

For each cohort × method × model (`unadj`, and `adj-PC1+PC2` where Stage 4 judged
composition adjustment defensible):

- Lengths **N = 50, 100, 200, 500**, taken as the top N genes by ascending
  p-value, ties broken by larger |log2FC| then gene symbol so the ordering is
  deterministic and independent of input row order (asserted in tests).
- Plus the **full padj < 0.05 set** where it contains ≥ 10 genes. Where it does
  not, that is recorded as a skip with its reason and **nothing is substituted**.

### 1.6 Empirical nulls

Two nulls, answering different questions, reported separately and never merged.

**Primary — matched-length random gene sets** (review Phase 3.2). Gene sets of
the same length are drawn without replacement from that cohort's eligible
universe and scored through the identical pipeline. **100,000 draws** for the
four fixed lengths; 10,000 for the variable-length full-significant sets, whose
cost scales with signature length (a 2,900-gene null at 100,000 draws would
exceed the rest of the stage combined). This null asks: *does this signature
separate better than an arbitrary gene set of the same size?*

**Secondary — label permutation**, 10,000 permutations per signature on a fixed
distance matrix. This asks: *does this signature separate these labels better
than chance labellings?*

The package's own helpers could not serve either role: `GenerateRandomSignatures()`
samples inside forked workers, so its output depends on core count and cannot be
reproduced exactly; and because a matched-length random draw does not depend on
which method or model produced the observed signature, one null can be shared
across all methods and both models — a 4–5× saving the helper cannot express.
Here every draw is generated single-threaded from a deterministic per-chunk seed
and only the scoring is parallelised, so **nulls are bit-identical for any core
count** (asserted in `tests/test_hobotnica_pipeline.R`).

Empirical p = (1 + #{null ≥ observed}) / (1 + n_draws). This finite-sample
correction is conservative, **cannot return zero**, and makes the attainable
floor explicit: 1.0 × 10⁻⁵ at 100,000 draws.

### 1.7 Two ceilings on the nulls, both reported

- **Combinatorial ceiling on the permutation null.** A cohort admits only
  C(n, n_case)/2 distinct label partitions, and H depends on the partition rather
  than on which side carries which name. A 5-vs-5 cohort therefore has just
  **126** distinct partitions, so its permutation p cannot fall below ≈ 1/126
  however many permutations are drawn; the 10,000 draws merely repeat. The
  primary random-gene-set null has no such ceiling, which is a further reason it
  is primary.
- **Group-size dependence of the no-structure baseline.** Because E[H] under no
  structure shifts with group sizes, the raw null mean is not interpretable
  against a fixed 0.5. `scripts/hobotnica/null_baseline.R` measures the baseline
  directly for each cohort's exact group sizes on a pure-noise matrix, and the
  reported diagnostic is the **excess over that baseline** (§6).

### 1.8 Multiple-testing correction

The pre-specified family is **all method × length combinations within one cohort,
one model, one null type** (review Phase 3.2: "BH correction within cohort").
Family sizes are reported so the correction is auditable. A stricter BH across
all cohorts simultaneously is reported as an additional column, not substituted
for the pre-specified family.

### 1.9 Pre-specified selection rule (Phase 3.3)

Among signatures with BH-adjusted empirical p < 0.05 within that cohort: take the
highest H; break ties by shorter length, then by method name alphabetically
(purely to make the rule deterministic). **If none qualifies, "no qualifying
signature" is recorded — selection is never forced.**

### 1.10 Guarding against circularity

An in-sample H-score is computed on the very samples whose case/control contrast
selected the signature's genes, so beating a random-gene-set null in-sample is
close to tautological. Three separate devices address this:

1. **Nested cross-validation** (Phase 3.4) for cohorts meeting the review's
   n ≥ 30-per-group threshold: 5 stratified outer folds, signature derived on
   training folds only, H scored on held-out samples. The gene filter,
   median-of-ratios normalisation and z-scoring parameters are all computed
   **train-only** and applied to the test fold; the test fold is used for nothing
   but computing distances and scoring. The in-fold DE is a deliberate mirror of
   `run_de_methods.R` and is **validated** by running it on the full sample set
   and checking it reproduces the committed Stage 2 output.
2. **A selection-aware null** for the cohorts too small for nested CV: permute
   the labels, **re-run the ranking** on the permuted labels, take the top N, and
   score. The resulting distribution is what the whole select-then-score pipeline
   produces when there is no real group difference. Restricted to Welch's t-test,
   because the ranking must be recomputed inside every iteration and the other
   methods take seconds to tens of seconds per fit; that is a computational
   constraint, not a claim that the others would behave identically.
3. **Cross-cohort transfer**: a signature derived in one cohort scored on another
   cohort's samples, which has no circularity at all.

### 1.11 Reporting magnitude alongside significance

With 100,000 draws the matched null is extremely tight (SD ≈ 0.006 at n = 124),
so an H only 0.05 above chance yields z ≈ 9 and p at the 10⁻⁵ floor. Every table
therefore reports, beside the p-value,

> **separation fraction** = (H − null mean) / (1 − null mean)

which is 0 at the null mean and 1 at perfect separation. It carries no
significance claim; it exists so that *statistically detectable* and
*discriminatory* are never conflated.

### 1.12 Identifier harmonisation

Applied before any signature is evaluated, using the committed Stage 3 HGNC map
(936 resolved deprecated symbols, 5 ambiguous and 433 unresolved, all retained
and flagged rather than guessed).

A deprecated symbol is renamed to its current counterpart **only when that
counterpart is absent from the cohort**. Where both appear in one cohort's own
matrix, that is direct evidence the cohort's quantification treated them as
separate features, and they are **not merged**. An earlier version did merge
them, and inspecting what it merged showed why that was wrong: it folded
`TTLL11-IT1` (an intronic transcript) into its host gene `TTLL11`, and combined
`USP12-AS2` with `USP12-AS1` and `BRWD1-IT2` with `BRWD1-AS1` — distinct
non-coding transcripts at one locus. 16 such pairs occur across these cohorts, 6
resolved only via HGNC's looser `alias_symbol` field, and one (`C9orf47` in
GSE185011) reached a top-500 signature. All Stage 5 results computed under the
old behaviour were discarded and the stage re-run. The disclosed cost of the
correction: a collided gene keeps its deprecated name in that cohort and will not
match the current symbol in cross-cohort comparison — a missed match rather than
a fabricated merge.

The same rule has to govern **DE-table** gene names, and in the first corrected
version it did not: six call sites still renamed them naively, so the DE table
and the expression matrix were in two different namespaces. A deprecated symbol
became a duplicate of the current one, de-duplication dropped one row, and the
survivor could carry the other gene's statistics. This was caught by the one
check whose purpose is to catch it — `nested_cv.R --validate-full-fit`, which
re-runs the in-fold DE mirror on the complete sample set and requires it to
reproduce the committed Stage 2 output. It disagreed by up to 0.35 in p-value on
GSE221521 (10 collided pairs) while GSE114192 (2 pairs, neither in the retained
gene set) agreed to 5.6 × 10⁻¹⁶. After the fix both agree to 5.55 × 10⁻¹⁶. The
rule now exists once, as `cohort_io.R::harmonise_names()`, used by both entry
points; Stage 5 was discarded and re-run a second time. Per-cohort collision
counts are reported in table T2 so the cost is visible rather than asserted.

### 1.13 Cohort scope

Per the established decision, **GSE185011 is PBMC, not whole blood**: it is
excluded from the whole-blood primary analysis and reported only as a separately
labelled PBMC sensitivity analysis. It is never pooled with whole blood.
GSE184050's GEO tissue field reads "peripheral blood"; it is retained as whole
blood per the Stage 1 assessment and flagged.

### 1.14 Reproducibility

Master seed 20261111, with a deterministic per-analysis derived seed recorded in
every output row so any null can be regenerated exactly. Software versions,
draw counts, parameters and timings are written to
`results/revised/hobotnica/run_manifest.json`. Seed derivation is collision-free
across the 96 keys actually used (asserted in tests). Every skipped, failed or
ineligible analysis is recorded in `skipped_analyses.csv` rather than omitted.

Two static guards run over every R file in the repository before any analysis
(`tests/syntax_check.R`): a parse pass, and a pass that wraps each script's
top-level code in a function and reports any variable it reads from the
enclosing scope that is neither assigned at top level in the script, nor
assigned at top level in anything it `source()`s, nor exported by an attached
package. The second pass exists because the first is not enough: factoring the
rename rule into `harmonise_names()` left one accounting column reading a local
that no longer existed, the file parsed, and the chain died 50 minutes in. The
new pass is verified to flag that exact regression.

Figures are produced by `scripts/hobotnica/make_figures.py` under
matplotlib 3.10.9, which was installed into this environment for the purpose and
is recorded here because it is not part of the analysis environment described in
`setup_env.sh`.

---

# Results

Chain completed 2026-11-12, all eight steps (`main`, `null_baseline`,
`transfer`, `nested_cv`, `selection_aware`, `covariate_controls`,
`transfer_spearman`, `tables`, `figures`). Every figure quoted below was
rendered and inspected. Tables referenced as T*n* are in
[`results/revised/hobotnica/stage5_tables.md`](../results/revised/hobotnica/stage5_tables.md),
generated from the committed CSVs.

## 2. What was evaluated, and what was not

**180 analyses computed, 25 recorded as skipped.** Every skip has the same
cause and is recorded individually: the cohort × method's full padj < 0.05 set
held fewer than 10 genes (15 of them held **zero**). Nothing was substituted in
their place, and no shorter minimum was adopted to rescue them.

Eligible gene universes (T2), after harmonisation, zero-variance exclusion and
restriction to Stage 2's own tested set:

| Cohort | eligible universe | symbols renamed in the DE table | vintage collisions kept separate |
|---|---|---|---|
| GSE181143 | 10,970 | 96 | 0 |
| GSE154881 | 12,267 | 0 | 0 |
| GSE114192 | 14,377 | 0 | 0 |
| GSE280402 | 16,941 | 0 | 0 |
| GSE221521 | 17,095 | 146 | 2 |
| GSE153315 | 18,437 | 618 | 2 |
| GSE184050 | 24,734 | 867 | 7 |
| GSE185011 (PBMC) | 28,095 | 719 | 3 |

The three cohorts with zero renames are not anomalies: their matrices are keyed
on Ensembl identifiers (18,611–23,978 Ensembl-only loci), so there are no
deprecated symbols to resolve.

## 3. Calibration: what "no structure" looks like in each cohort

Because E[H] shifts with group sizes, each cohort's random-gene-set null mean is
compared with a baseline measured on a pure-noise matrix at that cohort's exact
group sizes (T3c, `null_baseline.R`, Fig_S5a).

| Cohort | random null mean | no-structure baseline | excess | in baseline SDs |
|---|---|---|---|---|
| GSE154881 (5/5) | 0.722–0.739 | 0.498–0.499 | **+0.223 to +0.240** | **+3.29 to +3.77** |
| GSE185011 (5/5, PBMC) | 0.657–0.692 | 0.497–0.500 | **+0.158 to +0.195** | **+2.36 to +3.08** |
| GSE184050 (25/33) | 0.511–0.513 | 0.500 | +0.012 | +0.80 to +0.92 |
| GSE280402 (8/8) | 0.499–0.500 | 0.487–0.496 | +0.005 to +0.012 | +0.12 to +0.33 |
| GSE221521 (74/50) | 0.505 | 0.501–0.502 | +0.003 to +0.005 | +0.30 to +0.48 |
| GSE181143 (55/75) | 0.490–0.491 | 0.497–0.499 | −0.007 to −0.008 | −0.86 to −0.93 |
| GSE114192 (52/36) | 0.489 | 0.502–0.507 | −0.013 to −0.019 | −0.99 to −1.52 |
| GSE153315 (20/10) | 0.466 | 0.496–0.497 | −0.030 to −0.031 | −0.82 |

**Only two cohorts carry global case/control structure that an arbitrary gene
set already detects**, and both are 5-vs-5. In GSE154881 a *random* 500-gene set
scores H = 0.739. Any raw H-score from that cohort must be read against 0.74,
not against 0.50 — and certainly not against 0. Every other cohort sits within
±1.6 baseline SD of no structure.

## 4. In-sample H-scores: everything qualifies, which is the finding

All 180 analyses are BH-significant against their matched random-gene-set null —
within the pre-specified cohort × model × null-type family **and** under the
stricter all-cohort correction reported alongside it (T5). Against the
label-permutation null, 148 of 180.

When every analysis qualifies, qualifying carries no information. The
pre-specified selection rule (§1.9) therefore returned a selected signature in
**13 of 13** cohort × model families, with the note "*n* of *n* candidates
qualified" in every one (T7). That is the expected behaviour of a rule applied
to a circular statistic, not a finding about T2D.

What the in-sample scores do show is an inverse relationship with cohort size
(Fig_S5b). Mean realised share of the achievable separation range, unadjusted
model:

| Cohort | n | mean separation fraction |
|---|---|---|
| GSE154881 | 10 | 0.892 |
| GSE280402 | 16 | 0.630 |
| GSE184050 | 58 | 0.326 |
| GSE153315 | 30 | 0.155 |
| GSE114192 | 88 | 0.133 |
| GSE181143 | 130 | 0.090 |
| GSE221521 | 124 | 0.077 |
| *GSE185011 (PBMC)* | *10* | *1.000* |

Across the seven whole-blood cohorts, Spearman ρ(cohort size, separation
fraction) = **−0.929**, exact two-sided permutation p = **0.0067** (all 5,040
permutations of n = 7 enumerated rather than a t-approximation, which is not
reliable at this n). Apparent in-sample separation is predicted by how few
samples a cohort has. That is the signature of overfitting, and it is the
reason nothing in §4 is treated as evidence.

## 5. The selection-aware null: most of the in-sample signal is selection optimism

This is the most consequential control in the stage. Permuting the labels,
**re-running the ranking**, and re-scoring gives the distribution the whole
select-then-score pipeline produces when there is no real group difference.
Against the random-gene-set null, 180 of 180 analyses were significant. Against
the selection-aware null, **5 of 28** survive BH correction (T5, Welch's only —
see §1.10(2)).

| Cohort | observed H | selection-aware null mean | z | BH padj |
|---|---|---|---|---|
| GSE280402 (8/8), L=50 | 0.923 | **0.935** | −0.33 | 0.66 |
| GSE154881 (5/5), L=50 | **1.000** | **0.986** | +0.67 | 0.40 |
| GSE181143 (55/75), all L | 0.521–0.537 | 0.527–0.546 | −0.36 to −0.26 | 0.60 |
| GSE221521 (74/50), all L | 0.544–0.555 | 0.531–0.551 | +0.13 to +0.71 | 0.43 |
| GSE114192 (52/36), all L | 0.555–0.590 | 0.530–0.554 | +1.13 to +1.49 | 0.14 |
| GSE154881, L=500 | 1.000 | 0.808 | +2.66 | **0.028** |
| **GSE184050 (25/33), all four L** | 0.647–0.682 | 0.569–0.617 | **+2.39 to +3.14** | **0.012–0.017** |

Two results deserve to be stated plainly:

- **GSE280402's H = 0.923 is *lower* than its own selection-aware null mean of
  0.935.** A headline score that looks like near-perfect separation is below what
  the same pipeline produces from randomly permuted labels.
- **GSE154881's H = 1.000 is not significant at L = 50**, because the
  selection-aware null mean there is 0.986. Perfect separation is what this
  pipeline returns on a 5-vs-5 cohort regardless of the labels.

**One cohort survives this control consistently: GSE184050**, at all four
lengths. It is flagged, not promoted. GSE184050 is the pre-normalised-count
cohort (only limma-trend and Welch's could run), its GEO tissue field is the
ambiguous "peripheral blood" recorded as deviation B3, and it is **ineligible for
nested cross-validation** at 25 < 30 per group — so the stage's two leak-free
lines of evidence cannot corroborate each other on it.

## 6. Nested cross-validation: a small held-out effect, concentrated in one cohort

The in-fold DE mirror was validated before any fold was scored: it reproduces
the committed Stage 2 output at a maximum deviation of **5.55 × 10⁻¹⁶** in
p-value and 4.88 × 10⁻¹⁵ in log2FC for all six validated cohort × method
combinations. (Before the identifier fix of §1.12 it disagreed by up to 0.35 on
GSE221521; the check did its job.)

240 folds — 3 eligible cohorts × 4 methods × 4 lengths × 5 stratified outer
folds (T10, Fig_S5d):

| Cohort | n (T2D/Ctrl) | mean held-out H | mean separation fraction | above own null | BH-significant |
|---|---|---|---|---|---|
| GSE114192 | 52/36 | 0.5194 | **+0.056** | 64/80 | 59/80 |
| GSE181143 | 55/75 | 0.4958 | +0.016 | 57/80 | 16/80 |
| GSE221521 | 74/50 | 0.5171 | +0.006 | 50/80 | 10/80 |
| **All** | | 0.5108 | **+0.026** | 171/240 | 85/240 |

Four cohorts were recorded as ineligible with their reasons (minimum group size
8, 5, 10 and 25 against the review's own n ≥ 30 threshold). None was forced into
a 5-fold split that would have produced an unreliable number in a reliable-looking
format.

**This is not zero and is not rounded to zero.** Three qualifications apply:

1. **The magnitude is small.** A separation fraction of 0.056 places H 5.6% of
   the way from chance to perfect separation (0.519 against a 0.489 null).
   Detectable is not discriminatory.
2. **Folds are not independent.** The 80 folds within a cohort re-use the same
   samples across overlapping training sets, four methods and four lengths. The
   counts above are reported as counts; no p-value is computed from treating
   them as exchangeable draws.
3. **The ordering runs against a biological reading.** A shared T2D signal
   should be recovered better in larger cohorts. Instead the *smallest* of the
   three (GSE114192, n = 88) shows the most and the largest (GSE221521, n = 124)
   shows essentially nothing. Together with §7 this is more consistent with
   cohort-specific structure that survives within-cohort cross-validation than
   with a generalisable signal.

Note also that the two cohorts carrying this held-out signal, GSE114192 and
GSE221521, are precisely the two with **no sex or age metadata at all** (§8), so
demographic confounding cannot be excluded for them.

## 7. Cross-cohort transfer: the decisive analysis, and it is negative

A signature derived in one cohort and scored on another cohort's samples has no
circularity. 624 such transfers in the common whole-blood gene space, each
against its own matched-length random-gene-set null at 100,000 draws (T9,
Fig_S5c):

| Evaluation | n | mean H | mean matched null | mean separation fraction | above own null |
|---|---|---|---|---|---|
| In-sample (circular) | 104 | 0.6523 | 0.5319 | **+0.3056** | 104/104 (100%) |
| **Transferred to an independent cohort** | **624** | **0.5311** | **0.5309** | **−0.0015** | **317/624 (50.8%)** |

317 of 624 above null is a coin flip: exact binomial p = **0.719** against 50%.
Mean H − null across all transfers is **+0.00014**.

46 of 624 (7.4%) reach BH < 0.05 within their target family, modestly above the
≈5% expected under a complete null. They do not concentrate in an interpretable
way (1.0%–14.8% by target, 5.2%–11.5% by source), and their magnitudes are
negligible: median H − null = **+0.011**, maximum **+0.065**. Across all 624
transfers the range is −0.062 to +0.065.

**Zero significant transfers land in GSE154881** — the cohort whose raw H looked
most impressive before its group-size baseline was subtracted. An earlier
version of Fig_S5c plotted raw H and showed a solid red column there, which is
why the figure now plots H minus each target's own null (deviation B15).

**Metric sensitivity.** Repeating the entire transfer analysis under 1 − Spearman
correlation distance gives the same answer: mean transferred separation fraction
**+0.0034**, 324/624 (51.9%) above null, 18/624 significant. (The smaller
significant count partly reflects the 10,000-draw p-floor of 10⁻⁴ there, against
10⁻⁵ for the primary metric.) The central negative result does not depend on the
distance metric.

**PBMC, reported separately and never pooled** (T9d). 48 transfers into
GSE185011 were scorable and **116 were skipped for insufficient gene overlap** —
itself a measure of how far that cohort sits from the whole-blood gene space.
Of those scored, every source cohort's mean transferred H (0.637–0.740) sits at
or below GSE185011's own null (≈0.667–0.675). GSE185011's self-score of 0.999
against a null of 0.675 is the in-sample circularity of §4, not transfer.

## 8. Covariate negative controls

Each label scored on identical samples, each against its own matched null (T11):

| Cohort | covariate | diagnosis z | covariate z |
|---|---|---|---|
| GSE153315 | sex | 17.66 | **0.03** |
| GSE181143 | sex | 7.03 | **0.85** |
| GSE184050 | sex | 37.46 | **−1.77** |
| GSE184050 | age (median split) | 37.41 | **−5.52** |
| GSE154881 | age (median split) | 18.81 | **−2.06** |
| GSE153315 | age (median split) | 17.51 | **+5.90** |

Sex is cleanly negative wherever it could be tested: a disease signature does
not stratify sex. Age is negative in two cohorts. **GSE153315's age split reaches
z = 5.90** against its own matched null — below the pre-set flagging rule
(covariate z ≥ half the diagnosis z *and* > 2), so it is not flagged as
confounding, but it is reported rather than left to the threshold to suppress.

**What could not be tested matters more.** Three of seven whole-blood cohorts
have no usable covariate at all: GSE221521 and GSE114192 have **zero** samples
with sex or age, and GSE280402 has no rows in the covariate table. All seven
exclusions are recorded with reasons in `covariate_controls_skipped.csv`. The
two cohorts carrying the nested-CV signal are among them.

## 9. What the common gene space can and cannot see

This is a limitation of the decisive analysis and it is severe for a study about
long non-coding RNAs. The common whole-blood gene space is **7,852 genes**, and
retention through the intersection is wildly biotype-dependent (T9e):

| Biotype | in union of cohorts | in common space | retained |
|---|---|---|---|
| protein-coding | 18,975 | 7,726 | **40.7%** |
| lncRNA | 5,110 | **94** | **1.8%** |
| lncRNA \| pseudogene | 202 | 10 | 5.0% |
| pseudogene | 2,354 | 19 | 0.8% |
| other | 2,068 | 1 | 0.05% |
| unannotated | 8,181 | **0** | **0%** |

**The cross-cohort transfer analysis is, in effect, a test of protein-coding
signatures.** Only 94 lncRNAs are present in all seven whole-blood cohorts. The
negative transfer result of §7 is therefore strong evidence that no *evaluable*
signature transfers, and much weaker evidence about lncRNA signatures
specifically — most lncRNAs could not be evaluated across cohorts at all, because
the cohorts' own quantifications do not share them. This is a consequence of
coverage heterogeneity documented in Stage 3, not of a choice made here, but it
bounds what Stage 5 can conclude.

For context, lncRNA content of the evaluated in-sample signatures ranges from
1.1% (GSE114192) to 23.6% (GSE280402) (T6, Fig_S5e) — so the cohorts do rank
lncRNAs highly; those lncRNAs simply cannot be followed into other cohorts.

## 10. Unexpected findings

1. **A raw H-score of 1.000 can be below chance for its own pipeline.**
   GSE280402's 0.923 sits beneath its selection-aware null of 0.935. This was
   not anticipated at planning time and is the single clearest demonstration
   that the review's concern about H-score interpretation was well founded.
2. **The random-gene-set null is far too permissive on its own.** 180/180
   versus 5/28 is a four-fold difference in conclusion depending on which null
   is used. Reporting only the matched random null — the review's own Phase 3.2
   prescription, taken alone — would have produced a dramatically more positive
   and wrong account.
3. **The cohort that survives the selection-aware null (GSE184050) is not the
   cohort that shows held-out nested-CV signal (GSE114192).** The two leak-free
   controls point at different cohorts, which is what one expects from noise
   rather than from a shared effect.
4. **Chance-level H is ≈0.501, not 0**, and the package's own README says
   otherwise. Had the published description been taken at face value, every
   score in this report would have been read as strong separation.
5. **Identifier vintage collisions are not a clerical detail.** The first
   implementation merged `TTLL11-IT1` into `TTLL11`, and a merged gene reached a
   top-500 signature. Two separate rounds of Stage 5 results were discarded over
   identifier handling.

## 11. Limitations

- **In-sample H-scores are circular** and are retained only for comparing DE
  methods on one scale (review Phase 3.1). They are never read as validation.
- **The selection-aware null is Welch's-only**, a compute constraint, not a
  claim that the other methods behave identically.
- **Nested CV folds are not independent**; counts are reported, not p-values
  derived from treating them as exchangeable.
- **Nested CV was possible for only 3 of 8 cohorts**; the other five are below
  the review's n ≥ 30 threshold.
- **Covariate controls were impossible for 3 of 7 whole-blood cohorts**,
  including both cohorts with held-out signal.
- **The common gene space is 1.8% of lncRNAs** (§9). Conclusions about lncRNA
  transferability specifically are correspondingly weak.
- **The permutation null has a combinatorial floor** of ≈1/126 for a 5-vs-5
  cohort regardless of draw count (§1.7).
- **A vintage-collided gene keeps its deprecated name** in its cohort and will
  not match the current symbol across cohorts — a missed match, disclosed.
- **GSE184050's tissue is ambiguous** ("peripheral blood"); it is retained as
  whole blood and flagged (deviation B3). It is also the cohort that survives
  the selection-aware null.
- **No result here is experimental validation.** Nothing in this stage
  establishes biological mechanism.

## 12. Conclusion

On the assignment's central question — *whether any gene signature demonstrates
reproducible, statistically defensible discriminatory performance across
independent cohorts* — **the answer from Stage 5 is no.**

Transferred signatures score at their matched null (mean separation fraction
−0.0015; 50.8% above null, binomial p = 0.72), under both distance metrics
tested. The in-sample scores that look impressive are predicted by cohort size
(ρ = −0.929, p = 0.0067) and largely vanish against a selection-aware null
(180/180 → 5/28). Two residual signals exist and are reported rather than
dismissed: a small held-out effect within GSE114192 (separation fraction 0.056),
and GSE184050 surviving the selection-aware null at all four lengths. Neither
corroborates the other, neither transfers to another cohort, and for both the
available metadata cannot exclude demographic or technical confounding.

The honest summary is that these data support **statistical association within
individual cohorts** and do **not** support **cross-cohort reproducibility** —
the second tier of the evidence vocabulary fixed in
[`docs/revision_protocol.md`](revision_protocol.md) §A2.
