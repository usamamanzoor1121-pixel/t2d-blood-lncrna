# Revision protocol and deviation log

**Project**: re-analysis and manuscript revision of the T2D blood lncRNA study,
in response to Dr. Yulia Medvedeva's review
([`docs/review/medvedeva_review_2026-11.md`](review/medvedeva_review_2026-11.md)).
**Branch**: `scientific-revision-medvedeva`.
**Protocol opened**: 2026-11-11. **Last updated**: 2026-11-13.

This document exists so that a reader can tell which analyses were decided
*before* seeing their results and which were not, and can see every departure
from the plan with its date and reason. It is append-only in intent: Part B
entries are added, never rewritten, and a superseded decision is recorded as a
new entry rather than an edit to the old one.

**This is not a preregistration.** No analysis plan was deposited with OSF,
AsPredicted or any registry, and **nothing in this project may be described as
preregistered**. The review's own wording was *"Personally I'm not sure about
the preregistration but you may consider it"*, and it was considered and not
done: the primary analyses re-use data already analysed by the original
manuscript, so a registration written now could not be blind to those results
and would convey a stronger guarantee than the facts support. What this document
offers instead is weaker and honest: a dated, version-controlled record, with the
pre-specification of each stage committed before that stage's results existed
(commit hashes in Part C).

---

## Part A — what the revision commits to

### A1. Scope

The revision addresses the fifteen criticisms in the review. It does **not**
generate new experimental data, and no computational result here can substitute
for experimental validation.

### A2. Evidence vocabulary, fixed in advance

Every claim in the revised manuscript must be placed in exactly one of these
tiers, and the tier named:

| Tier | Means | Does **not** mean |
|---|---|---|
| Statistical association | a difference detected in one cohort at a stated threshold | reproducible, or causal |
| Cross-cohort reproducibility | the same direction and magnitude in independent cohorts | mechanistic |
| Functional prediction | computational annotation, enrichment or motif evidence | demonstrated function |
| Biological mechanism | a specified molecular pathway | established in T2D blood |
| Experimental validation | wet-lab confirmation | **not present anywhere in this project** |

### A3. Pre-specified analyses per stage

Each stage's choices are written into a plan document **committed before that
stage's analysis runs**; the plan is not edited afterwards to match what came
out. Stage 5's is [`docs/stage5_execution_plan.md`](stage5_execution_plan.md).

Fixed in advance and not tuned afterwards:

- **Every eligible method is reported.** No method is dropped for producing a
  weaker result, and no method is selected because it produces a stronger one.
- **Signature lengths** N = 50, 100, 200, 500, plus the full significant set
  where it reaches 10 genes. Lengths were not chosen after inspecting scores.
- **Hobotnica nulls**: matched-length random gene sets are primary, ≥ 10,000
  draws (100,000 for the fixed lengths); label permutation is secondary.
  Empirical p = (1 + #{null ≥ observed}) / (1 + draws), which cannot return 0.
- **Multiple testing**: BH within a pre-declared family (cohort × model × null
  type), with family sizes reported. A stricter all-cohort correction is
  reported *in addition*, never substituted.
- **Selection rule**: highest H among BH-significant signatures, ties broken by
  shorter length then method name. If nothing qualifies, "no qualifying
  signature" is recorded — selection is never forced.
- **Thresholds are never optimised against the data used to evaluate them.**
- **Negative and inconclusive results are reported with the same prominence as
  positive ones.**

### A4. Decisions reserved for the authors

These are not settled by the analysis code. Each has a decision report in
[`docs/decision_reports/`](decision_reports/) stating options, consequences and
the recommendation, and the code implements only what the authors chose:

cohort inclusion and exclusion · tissue comparability · covariate selection ·
deconvolution reference suitability · the cross-cohort replication criterion ·
biological interpretation of any surviving candidate.

### A5. Standing prohibitions

No fabricated or imputed result of any kind — no invented p-value, effect size,
H-score, deconvolution estimate, power figure or enrichment term. No silent
method substitution: where a planned tool was unavailable, the substitute is
named as a substitute (Part B). No claim of preregistration (above). AI
assistance is disclosed in the Methods and acknowledgements per the review's own
condition; every agent-generated script has a human-reviewed test with a
documented expected output.

---

## Part B — deviation log

Chronological. "Impact" states what changed in the results, not merely in the
code.

### B1 · 2026-11-11 · Review text initially unavailable
The review was referenced as a file (`Pasted markdown(5).md`) that did not exist
anywhere on the machine. Stage 0 proceeded from the master instruction's
restatement of the fifteen criticisms, **flagged as a restatement**. The verbatim
review was later supplied directly, stored at
`docs/review/medvedeva_review_2026-11.md`, and the gap analysis reconciled
against it in an addendum.
**Impact**: none on results; one documentation addendum.

### B2 · 2026-11-11 · GSE185011 is PBMC, not whole blood
GEO metadata shows PBMC, not whole blood. Pooling it with whole-blood cohorts
would mix a leukocyte-subset-depleted compartment with one containing
granulocytes.
**Deviation**: the cohort is excluded from the whole-blood primary analysis and
retained only as a separately labelled PBMC sensitivity analysis. It is never
silently combined.
**Impact**: the primary analysis has 7 cohorts, not 8, from Stage 5 onward.
Recorded in `docs/decision_reports/gse185011_pbmc_tissue_mismatch.md`; enforced
by `WHOLE_BLOOD_COHORTS` in `scripts/lib/cohort_io.R`.

### B3 · 2026-11-11 · GSE184050's tissue field is ambiguous
Its GEO tissue field reads "peripheral blood", which does not distinguish whole
blood from PBMC. It is **retained as whole blood** per the Stage 1 assessment and
flagged wherever it appears, rather than excluded on a guess.
**Impact**: a disclosed residual risk in the primary analysis, not a change.

### B4 · 2026-11-11 · Four DE methods could not be run on every cohort
The review asks for DESeq2, edgeR, limma-voom and Welch's per cohort. Two
cohorts have no raw counts (GSE185011 is FPKM; GSE184050 is pre-normalised), so
the three count-based methods are inapplicable there — running them on
transformed values would violate their own distributional assumptions.
**Deviation**: those two cohorts run **limma-trend and Welch's** only, with the
reason recorded in each cohort's run manifest. GSE280402's estimated
(fractional) counts are rounded to integers, disclosed.
**Impact**: method coverage is 4 methods × 6 cohorts + 2 methods × 2 cohorts, not
4 × 8. Stated in `docs/stage2_de_methods_report.md` §3.

### B5 · 2026-11-11 · CIBERSORTx unavailable; xCell substituted
CIBERSORTx requires a licence and a Docker image that could not be obtained.
**Deviation**: xCell 1.1.0 used instead, chosen because its panel includes
neutrophils — the cell type whose variation matters most in whole blood.
**Impact**: deconvolution estimates are xCell enrichment scores, not CIBERSORTx
absolute fractions, and are described as such everywhere. It is **not** claimed
that CIBERSORTx was used. Recorded in
`docs/decision_reports/cibersortx_access.md`.

### B6 · 2026-11-11 · Cell-composition adjustment refused for 3 of 8 cohorts
Adjustment was applied only where it was statistically defensible. Three cohorts
failed the pre-stated criteria: GSE280402 (n = 16 < 20), GSE185011 (n = 10 < 20,
and PBMC), and GSE154881 (n = 10 < 20, and the two retained composition PCs
explain 66.9% of the variance of the condition indicator itself — adjusting would
remove much of the contrast being tested).
**Deviation**: those cohorts have **no adjusted model**, rather than a forced one.
**Impact**: `adj-PC1+PC2` results exist for 5 cohorts; each refusal is recorded
with its residual df, maximum |r(PC, condition)| and R², never silently dropped.
Separately, where adjustment *was* applied it removes 75–98% of within-cohort DE
signal, almost identically for coding (88.0%) and non-coding (89.7%) genes —
reported as a finding, not buried.

### B7 · 2026-11-11 · statsmodels' power solver replaced
`statsmodels.stats.power.solve_power` returned non-monotonic minimum detectable
effects and `power()` returned `nan` at genome-wide alpha.
**Deviation**: a closed-form t-quantile MDE calculation with a monotonicity
self-check across all 16 (ratio, power, alpha) combinations, validated against
statsmodels to 1.8% in the range where statsmodels is finite.
**Impact**: the reported power figures come from the replacement, disclosed.

### B8 · 2026-11-12 · Hobotnica's own null helpers not used
`GenerateRandomSignatures()` samples inside forked workers, so its output depends
on core count and cannot be reproduced exactly; and because a matched-length
random draw does not depend on which method produced the observed signature, one
null can be shared across methods — a 4–5× saving the helper cannot express.
**Deviation**: draws are generated single-threaded from deterministic per-chunk
seeds and only the scoring is parallelised. `Hobotnica::Hobotnica()` itself — the
scoring function — is used **unmodified**; nothing reimplements the algorithm.
**Impact**: nulls are bit-identical for any core count (asserted in tests).
Three further defects in the package's unexported helpers are documented in
`docs/stage5_hobotnica_report.md` §1.3 and not depended upon.

### B9 · 2026-11-12 · Label-permutation null demoted to secondary
A cohort admits only C(n, n_case)/2 distinct label partitions — just **126** for
a 5-vs-5 cohort — so its permutation p cannot fall below ≈ 1/126 however many
permutations are drawn.
**Deviation**: the matched-length random gene-set null is primary; permutation
results are reported alongside with the ceiling stated.
**Impact**: interpretive, and it prevents a false floor being read as strong
evidence.

### B10 · 2026-11-12 · Nested cross-validation restricted by cohort size
The review's own threshold is n ≥ 30 per group. Three cohorts meet it
(GSE221521 74/50, GSE181143 55/75, GSE114192 52/36); five do not.
**Deviation**: nested CV runs on those three only. For the rest, a
**selection-aware null** (permute labels, re-run the ranking, re-score) is used
instead, as the review's own fallback. That null is restricted to Welch's
t-test because the ranking must be recomputed inside every iteration.
**Impact**: held-out H-scores exist for 3 cohorts. The restriction to Welch's is
a computational constraint and is **not** a claim that the other methods would
behave identically. Forcing a 5-fold CV on a 5-vs-5 cohort was rejected as
producing an unreliable number with a reliable-looking format.

### B11 · 2026-11-12 · Gene-symbol vintage collisions were being merged (bug)
The first harmonisation implementation summed rows when a cohort carried both a
deprecated symbol and its current counterpart. Inspecting what it merged showed
why that is wrong: it folded `TTLL11-IT1` (an intronic transcript) into its host
gene `TTLL11`, and combined `USP12-AS2` with `USP12-AS1` and `BRWD1-IT2` with
`BRWD1-AS1` — distinct non-coding transcripts at one locus. 16 such pairs occur
across these cohorts, 6 reachable only through HGNC's looser `alias_symbol`
field, and one (`C9orf47` in GSE185011) had reached a top-500 signature.
**Deviation**: where both names are present, neither is renamed — that is direct
evidence the cohort's own quantification treated them as separate features.
**Impact**: all Stage 5 results computed under the old behaviour were
**discarded**, not corrected in place, and the stage re-run (commit `9f9a457`).
Measured effect on the re-run: GSE221521 renames fell 323 → 313 and H-scores
moved by 1 × 10⁻⁶ – 6 × 10⁻⁶. Disclosed cost: a collided gene keeps its
deprecated name in that cohort and will not match the current symbol across
cohorts — a missed match, never a fabricated merge.

### B12 · 2026-11-12 · The same collision rule was missing from DE tables (bug)
B11 fixed the expression matrix but left six call sites renaming **DE-table**
gene names naively, putting the DE table and the matrix in two different
namespaces: a deprecated symbol became a duplicate of the current one,
de-duplication dropped one row, and the survivor could carry the other gene's
statistics.
**Found by**: `nested_cv.R --validate-full-fit`, the check whose only purpose is
to confirm the in-fold DE mirror reproduces committed Stage 2 output. It
disagreed by up to 0.35 in p-value on GSE221521 (10 collided pairs) while
GSE114192 (2 pairs, neither retained) agreed to 5.6 × 10⁻¹⁶. After the fix
GSE221521 agrees to 5.55 × 10⁻¹⁶.
**Deviation**: one shared `harmonise_names()` now implements the rule for both
matrix rownames and gene-name vectors.
**Impact**: all Stage 5 results were **discarded a second time** and the stage
re-run (commits `32888a1`, `d057e96`). A follow-on defect — a removed local
variable still referenced by one accounting column — killed the first relaunch
50 minutes in; `tests/syntax_check.R` gained a static undefined-global pass,
verified to flag that exact regression.

### B13 · 2026-11-12 · "1kachenko" author-name discrepancy not investigated
An apparent corruption of an author name in the manuscript's reference material.
**Decision**: recorded as an unresolved editorial discrepancy, **no analysis or
manuscript content changed on its basis**, and no further time spent on it.
**Impact**: none. Recorded in
`docs/decision_reports/manuscript_provenance_1kachenko.md`.

### B14 · 2026-11-12 · Transfer analysis repeated under a second distance metric
Not a deviation but a pre-committed sensitivity analysis, logged for
completeness: the cross-cohort transfer is re-run under 1 − Spearman correlation
distance so the central result is tested against the metric choice rather than
asserted to be independent of it. Both metrics' outputs are retained and
reported; neither is selected on the strength of its result.

### B15 · 2026-11-12 · Transfer heatmap corrected from raw H to null-relative H
A dry run of the figure step (against the outputs later discarded under B12)
showed the cross-cohort heatmap of **raw** transferred H-scores putting a solid
red column under GSE154881 — every source appearing to transfer into it at
H = 0.69–0.76. That is a group-size artefact: GSE154881 is 5-vs-5 and its
measured no-structure baseline is +0.233 above chance, so an **arbitrary** gene
set scores ≈ 0.74 there.
**Deviation**: the heatmap now shows H minus that target's own matched
random-gene-set null, diverging about 0, with each target's null mean printed in
its axis label. Raw H and the null means are unchanged in the CSV and in tables
T9/T10 — the display is corrected, nothing is removed.
**Direction of the change**: it makes the result look *weaker*, not stronger —
the whole matrix collapses to within ±0.042. Logged because a presentation
change made after seeing data should be auditable either way.
Separately, GSE185011 is now labelled `[PBMC]` on every panel it appears in; it
had been shown unlabelled in grids beside whole-blood cohorts, which is the
silent combination B2 forbids. `matplotlib` 3.10.9 was installed to run the
figure step at all; it was absent from this environment.

### B16 · 2026-11-13 · `sva` installed for the ComBat-seq comparison
Review item 5 asks for a ComBat-seq-style pooled comparison. `sva` was absent
from this environment. It was installed rather than substituted with a different
batch-correction method presented as ComBat-seq.
**Scope limit, stated with the result**: ComBat-seq needs integer counts, so the
two pre-normalised cohorts cannot enter it, and the PBMC cohort is never pooled —
6 of 8 cohorts participate, named in the output.

### B17 · 2026-11-13 · edgeR's unsigned F statistic inflated Stouffer's z (bug)
Stage 6's first run passed Stage 2's `stat` column to Stouffer's method as the
per-cohort direction. edgeR's `glmQLFTest` reports an **F statistic, which is
always positive**, so every cohort appeared to agree.
**Measured impact**: 6,634 "significant" protein-coding genes for edgeR against
2–33 for every other method.
**Fix**: the direction is taken from `log2FC`, which is also what the original
manuscript's `sign(t_stat)` meant, and is identical to `sign(stat)` for the four
signed-statistic methods. edgeR falls to 70. A regression test asserts that an
unsigned statistic inflates the combined z. No result computed before the fix
was reported anywhere.

### B18 · 2026-11-13 · Two Stage 6 figures corrected after inspection
Logged because a presentation change made after seeing data should be auditable.
(a) The pooled-vs-meta figure compared **different gene universes and cohort
sets** (7,942 genes / 6 cohorts against 15,096 / 7). `pooled_vs_meta_matched.py`
now forces a like-for-like comparison; the headline contrast (723 vs 0) survives.
(b) The forest plots showed the **PBMC cohort's point beside whole-blood pooled
estimates** — the silent combination B2 forbids. Restricted to whole-blood
cohorts, and the figure now contrasts the three smallest p-values (all highly
heterogeneous) with the three most consistent genes, which is the distinction
the report turns on.

### B19 · 2026-11-13 · No consensus positive-control signature exists
Review item 12 asks for a positive control. A literature check run **before any
control was selected** found **no consensus, broadly replicated single-gene
whole-blood T2D transcriptomic signature** — only single-study candidates
(ICE2/NHLRC2/RPS24, CLOCK/MARK2, assorted transcriptional risk scores) that do
not confirm one another.
**Deviation**: instead of the forbidden substitution (the original manuscript's
own unvalidated 5-gene list), four non-interchangeable control tiers were used —
a technical machinery control (sex-differential genes), a whole-blood biological
control at module level (the IMI-DIRECT neutrophil granule set, n = 2,916), a
tissue-mismatched single-gene control (TXNIP, PBMC evidence), and a tissue
control (haemoglobin genes). Both literature sources were retrieved from Europe
PMC and quoted; neither full text could be opened, and that is disclosed.
**Impact**: the framework's ability to recover a *known lncRNA* T2D signal
remains **untested**, because no such independently established signal exists to
test against. That gap is stated in the report rather than papered over.

### B20 · 2026-11-13 · One new DE contrast computed (sex)
Stage 2 only ever ran T2D vs Control, so the machinery control required a
contrast that did not exist.
**Deviation**: `scripts/stage7/sex_contrast_de.R` runs it, reusing the
committed Stage 2 loader, normalisation and Welch's implementation with only the
label changed. No T2D result was recomputed or modified.
**Impact**: adds `sex_contrast_de.csv.gz`; validates the machinery end to end.
4 of 7 whole-blood cohorts have no sex annotation and are recorded as skipped.

### B21 · 2026-11-13 · Leave-one-out stability classifier corrected (bug)
A 3-cohort gene drops out of any leave-one-out analysis that removes one of its
contributing cohorts, because it then falls below the 3-cohort minimum. The
first classifier compared "significant in all leave-one-out analyses *that
contained it*", so such a gene scored **"highly stable" on 4 of 7** — the
opposite of the truth, since it was never tested against the removals that
matter.
**Fix**: a gene evaluable in fewer than 7 leave-one-out analyses is
**inconclusive**, with the reason recorded per gene — which is what the design
document's own wording ("fewer than 3 contributing cohorts after removal")
always meant.
**Impact**: ANKRD18A, LGALS9C, H1-5 and SNHG19 move from "highly stable" to
inconclusive, and **no gene in any track reaches "highly stable"**. Because
lncRNAs are concentrated at low coverage, this falls hardest on the track the
manuscript is about. A test asserts no gene can be called highly stable without
all 7 analyses.

### B22 · 2026-11-13 · Stage 6's headline candidate does not survive Stage 7
Not a methodological deviation but a **substantive correction**, logged because
it changes a conclusion already written down. Stage 6 reported GABPB1-AS1 as the
one original candidate that survived: positive in all seven cohorts measuring
it, *I²* 0–10%, significant under three methods. Leave-one-cohort-out finds it
significant in **2 of 7**, most influenced by GSE184050 — the ambiguous-tissue
cohort. ZBED3 is 3 of 7.
**Impact**: `docs/stage_tracker.md` and the Stage 7 report state the correction
explicitly. Directional consistency and robustness to cohort removal are
different properties; these genes have the first and not the second.

### B23 · 2026-11-13 · The binomial concordance weighting, benchmarked at last
Stage 6 deferred judgement on option 3 of the coverage-bias decision report,
computing the binomial weighting as one of four variants and explicitly
declining to promote it. Simulation now settles it, and the answer is split.
**Measured**: under cohort-specific confounding — the regime these cohorts are
demonstrably in — fixed-effect synthesis returns **58% false discoveries** and
Stouffer 41%, while a directional-concordance gate holds at 14%. But that gate
**cannot declare any gene below 6 cohorts** (6-of-6 agreement, p = 0.03125, is
the smallest attainable post-hoc probability clearing 0.05), its sensitivity at
3 cohorts is exactly **zero**, and **745 of 984 evaluable lncRNAs (75.7%)** sit
below 6 cohorts — a measured 3.3× biotype penalty.
**Decision**: option 3 (retain several criteria as complementary sensitivity
analyses) for the protein-coding track, and option 4 (**this cohort structure
does not support a reliable single replication criterion**) for the lncRNA
track. No criterion is promoted for producing more findings.

### B24 · 2026-11-13 · Stage 7's "82 moderately stable genes" is a row count
`docs/stage7_validation_report.md` §4.1 reports 82 moderately stable
protein-coding genes. The Stage 7 classifier is keyed on **(gene, method,
model)** and that table is a `groupby(...).size()`, so 82 counts **rows**: 60
distinct genes, each counted once per DE method under which it qualified
(welch_t 43, DESeq2 18, edgeR 14, limma-voom 7). The same arithmetic applies to
every other cell of that table.
**Effect**: the Stage 8 primary enrichment input is the **60 distinct genes**.
Nothing was added to or removed from the Stage 7 class; only the per-method
duplication was collapsed, which is what an enrichment input requires. Both
numbers are reported together everywhere so neither can be quoted alone. This
is a correction to the Stage 7 report's **wording**; no Stage 7 computation
changes, and the classification file itself was not touched.

### B25 · 2026-11-13 · Two enrichment diagnostics added after the first run
The pre-specified diagnostic was leave-one-gene-out. The first Stage 8 run
showed it is not sufficient: gene set S2 returned **136 significant Reactome
pathways**, 112 of which contain the same replication-dependent histone genes
and 62 of which rest on an identical seven-gene list. Leave-one-out passed them
all, correctly — removing one of seven histone genes leaves six.
**Added**: (i) term-redundancy clustering by Jaccard similarity of input-gene
sets, so a term count cannot be read as a finding count; (ii) a
leave-one-HGNC-gene-family-out test, which flags 117 of those 136.
**Effect on the primary result**: it removes four GO:CC mitochondrial-ribosome
terms from consideration (one family, MRPL22/33/34) and leaves the granule
cluster standing. A bug in the first implementation of both — re-deriving the
BH family from the size filter alone, so terms were re-adjusted against
thousands the primary analysis never tested and everything looked fragile — was
found and fixed before any result was reported.

### B26 · 2026-11-13 · A Stage 6 test had silently skipped since Stage 6 (bug)
Running the Stage 0–7 regressions for Stage 8 showed section 11 of
`tests/test_stage6_meta.py` printing `[SKIP] coverage table not built yet`
while the table plainly exists. The test looked for
`gene_cohort_coverage.csv`; the committed file is `.csv.gz`. Three coverage
assertions had therefore never executed.
**Effect**: fixed to read the gzipped file; the three assertions now run and
pass. No Stage 6 result changes — the defect was in the test, not the analysis.

### B27 · 2026-11-13 · The virtual environment had been deleted and was rebuilt
`venv/` was removed by an earlier disk-cleanup pass (`PROJECT_CLEANUP/`,
492 MB recovered) and had to be rebuilt before any Stage 8 code could run. All
six pinned direct dependencies were reinstalled at their **exact**
`requirements.txt` versions (Python 3.10.12, pandas 2.3.3, numpy 2.2.6, scipy
1.15.3, statsmodels 0.15.0, matplotlib 3.10.9, requests 2.34.2).
**Disclosed difference**: statsmodels 0.15.0 now pulls `formulaic`, `narwhals`,
`wrapt`, `typing-extensions` and `tzdata`, which post-date the transitive block
in `requirements.txt`. None is imported by this project's own code.

### B28 · 2026-11-13 · WSL has no working DNS on this machine
`nameserver 10.255.255.254` does not resolve; raw IP routing works, and `sudo`
is password-locked so `/etc/resolv.conf` cannot be repaired. Every network
fetch (annotation resources, Europe PMC, GTEx, UniProt) was therefore performed
from the **Windows** side and landed in `data/reference/` or the Stage 8 cache;
all computation runs in the WSL venv offline.
**Effect on reproducibility**: none on the analysis, which is fully offline. The
one network-dependent script, `scripts/enrichment/fetch_external_evidence.py`,
is portable and runs under either interpreter wherever DNS works; its 134
requests are recorded with status in `external_evidence_fetch_manifest.csv`.

### B29 · 2026-11-13 · Stage 8's motif re-run is not implemented
`docs/stage_tracker.md` and `docs/implementation_roadmap.md` scope Stage 8 as
"functional enrichment **+ motif re-run**". Only the enrichment and
interpretation half is implemented. The HOCOMOCO v11 re-run against the
Stage 3-corrected candidate list was not attempted and remains open.
**Effect**: Stage 8 is recorded as complete *for its enrichment half only*, and
the motif item is carried forward explicitly rather than quietly dropped.

### B30 · 2026-11-13 · The Stage 9 audit's tie-break hypothesis was wrong
`docs/stage9_motif_audit.md` §4.2 was written before Track A ran and asserted
that, because 86 of the 90 originally reported motif rows score exactly 1.0,
the top-10 selection must be resolved by MEME-file order. **Track A refutes
this: the retained top-10 equals the first ten qualifying motifs in file order
for 0 of 9 genes.** Only 8–18 motifs per gene reach 1.0, not ~60, so the
top-10 is a genuine score ranking.
**Effect**: the audit's §4.2 carries a marked correction pointing here; the
report states the corrected finding. What survives is narrower and still
material — the truncation discards tied-equal evidence: **19 perfect (1.0)
matches were dropped** across the nine genes, including **8 of SIGLEC17P's
18**, so reporting NR1H4 at SIGLEC17P while not reporting its equally perfect
RARG, SOX9, TGIF1 and UBIP1 matches is a selection among equals. The central
criticism — that the original workflow contains **no statistical test at all**
— is unaffected.

### B31 · 2026-11-13 · Stage 9's real-promoter background is bounded by fetch reliability
Stage 9's Track D specifies two backgrounds: dinucleotide-preserving shuffles
(offline, exactly composition-matched) and real promoters of genes sampled from
the Stage 6 eligible universe. The second needs one Ensembl REST fetch per
promoter, and that endpoint answers in 5–15 s here and intermittently hangs — a
first fetch attempt stalled for roughly three hours and had to be killed.
**Effect**: the fetch was made resumable, prioritised and wall-clock-bounded.
Every observed gene set was retrieved in full (60/60, 28/28, 9/9, 7/7), so no
primary result depends on this; the real-promoter background and the
window/transcript sensitivity variants are reported at their **realised**
counts, which are recorded in `sequence_fetch_manifest.tsv`, and are never
padded or substituted. The shuffle background, which carries the primary
statistics, requires no network at all.

### B32 · 2026-11-13 · The pre-specified permutation test could not reject anything
`docs/stage9_motif_audit.md` §7 pre-specified an empirical p-value from
dinucleotide-preserving shuffles. Running it exposed an arithmetic flaw in that
design: an empirical p from R replicates cannot fall below 1/(R+1), which at
R = 50 is 0.0196, and with **769 motifs in the BH family the best attainable
adjusted p at rank 1 is 0.0196 x 769 = 15.08**. No motif could have reached
BH < 0.05 however strong its signal; 100 motifs in the 60-gene set sat exactly
at the floor. Reaching a 6.5e-5 raw p by permutation would need ~15,400
replicates per promoter, which is not affordable here.
**Effect**: reporting "nothing is significant" from that statistic alone would
have presented a limit of the design as a property of the biology. The same
shuffles are therefore also used to estimate each gene's per-motif hit
probability, and the null count across a set is computed as the **exact
Poisson-binomial** over those probabilities - continuous, unfloored, and
verified in `tests/test_stage9.py` against the binomial and against brute-force
enumeration. Its added assumptions (independence across genes given the shuffle
model; sampling error in the per-gene probabilities, handled by Jeffreys
shrinkage) are stated in the code and in the report. Both statistics are
reported side by side; the floored one is never used to claim a null.
**This changed the result**: 0 significant motifs under the floored statistic
became 43 (60-gene set) and 18 (cohort-dependent set) against shuffled DNA -
and still **0** against real promoters, which is the comparison that answers
the question.

### B33 · 2026-11-13 · The shuffle ensemble was not reproducible across processes (bug)
`motif_core.build_background` and `run_motif_analysis.shuffle_null` seeded each
shuffle with `abs(hash(gene))`. Python salts `hash()` per process
(PYTHONHASHSEED), so the ensemble differed between runs while the module
docstring claimed determinism and a test asserted it — the test only ever ran
inside a single process, so it could not detect this.
**How it surfaced**: two runs of the same analysis on the same inputs returned
**43** and then **46** motifs significant against shuffled DNA for the 60-gene
set (and 18 then 17 for the cohort-dependent set). The discrepancy was noticed
because those counts were expected to be identical.
**Fix**: seeding now uses a fixed SHA-256 digest of the sequence name
(`motif_core.stable_seed`), and `tests/test_stage9.py` checks reproducibility by
running the generator in **subprocesses under different PYTHONHASHSEED values**
and requiring identical output.
**Impact on conclusions**: none. The counts that moved are the shuffle-background
numbers, which the report already treats as "real promoters are not random
sequence" rather than as a finding; the promoter-background result — **0
enriched motifs in the primary gene set** — is unchanged, as is Track A's exact
reproduction. The committed numbers are from the run after the fix.

### B34 · 2026-11-13 · B29 resolved
The Stage 8 motif re-run carried forward as **B29** is complete. The original
workflow was reconstructed and **exactly reproduced** (90 of 90 rows, identical
scores and positions), re-analysed against two backgrounds with BH correction,
assessed for motif redundancy and influential genes, checked against the Stage 8
granule set, and interpreted against external evidence. See
`docs/stage9_motif_report.md`.
**B29 is closed.** Two limitations are carried forward, neither affecting any
conclusion: the -500/+500 window variant covers 49 of 60 genes (B31), and the
real-promoter background is 200 promoters.

### B35 · 2026-11-14 · GSE221521 is not the largest cohort (correction)
`docs/stage7_validation_report.md` §4.2 describes GSE221521 as "the largest
cohort (124 samples)". It is not. **GSE181143 has 130 samples (55 T2D / 75
control)**; GSE221521's 124 (74 T2D / 50 control) is the largest *case group*,
not the largest cohort. The error was found in Stage 10 when
`scripts/manuscript/validate_manuscript_numbers.py` derived the largest cohort
from the committed per-sample covariate table and returned a different
accession from the one the first manuscript draft had copied from the Stage 7
report.
**Impact on conclusions**: none. The leave-one-out finding is about
*influence*, not size, and GSE221521 is correctly the most influential cohort —
named as most influential for 87 of the significant rows, more than any other.
Only the parenthetical justification was wrong. The revised manuscript
therefore describes GSE221521 as the cohort with the largest case group and the
most influential cohort under leave-one-out, and the Stage 7 report's
parenthetical is corrected in place with a dated note. No Stage 7 result file
is altered.

---

## Part C — pre-specification audit trail

Each plan document was committed before the corresponding results existed, so
the ordering is checkable in git history rather than asserted here.

| Date | Commit | What it fixed in advance |
|---|---|---|
| 2026-11-11 | `408646c` | Stage scope, gap analysis, roadmap, explicit non-goals |
| 2026-11-11 | `11af195` | Cohort/covariate audit and the GSE185011 tissue decision, before any revised DE ran |
| 2026-11-11 | `fe0f588` | DE method set, gene filter, covariate handling |
| 2026-11-11 | `cd0868e` | Annotation and identifier-harmonisation rules, before cross-cohort replication |
| 2026-11-11 | `1fe700d` | Deconvolution adjustment-validity criteria, before adjusted DE was interpreted |
| 2026-11-12 | `b0ccc3c` | `docs/stage5_execution_plan.md`: lengths, draws, null types, selection rule, correction families |
| 2026-11-13 | `910dba6` | `docs/stage7_design.md`: the four control tiers, ten simulation scenarios, metrics, and the leave-one-out stability thresholds — all fixed before any Stage 7 result existed |
| 2026-11-13 | `a80ddf4` | `docs/stage6_design.md`: three tracks, coverage strata, synthesis methods, BH families, the binomial null — written before any Stage 6 code existed |
| 2026-11-13 | `6fe890a` | `docs/stage9_motif_audit.md`: the original-workflow reconstruction, the recovered and unrecoverable parameters, the four analysis tracks, the background design and the reproduction-status vocabulary — written before any Stage 9 analysis code existed |
| 2026-11-13 | `0af04fb` | `docs/stage8_design.md`: the four gene-set inputs, the four background universes, the term-size window, the BH family definition, the closed candidate-disposition vocabulary, the lncRNA descriptive-only rule and the list of conclusions the stage is not permitted to draw — all fixed before any Stage 8 result existed |

## Part D — what remains open

- ~~Stage 8's motif re-run (B29)~~ — **resolved in Stage 9** (deviation B34).
- Stages 10–11 are not started; their pre-specification is not yet written.
- Stage 9 carries two disclosed limitations: the -500/+500 promoter-window
  sensitivity variant covers 49 of 60 genes (B31), and the real-promoter
  background is 200 promoters. Neither affects a conclusion.
- No analysis in any stage constitutes experimental validation.
- No result is to be described as preregistered (Part A).
- The Stage 8 enrichment finding is **not independent** of the Stage 7 PC-B
  positive control (deviation B24's companion result, reported in
  `docs/stage8_enrichment_report.md` §7.4), and no future stage may describe it
  as an independent replication.
