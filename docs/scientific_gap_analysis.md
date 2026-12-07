# Scientific Gap Analysis — Response to Dr. Yulia Medvedeva's Review

Date: 2026-11-11
Source of review content: Part 2 of the user's master instruction (verbatim 15-item
review); no separate review file was found on disk (see `docs/technical_audit.md` §1).

Status legend: **Done** / **Partial** / **Not started** / **Blocked (needs decision)**.

| # | Review item | Existing implementation | Required improvement | Implementation status | Validation strategy |
|---|---|---|---|---|---|
| 1 | Statistical power — small cohorts (n=5/5), distinguish nonsignificance from absence | QQ-plot genomic-inflation check (λ=1.08) is the *only* existing power-adjacent evidence; no formal power/MDE calculation anywhere; manuscript language already hedges ("not consistently reproducible... at present public sample size levels") but the Conclusions section still edges toward "does not produce a consistent signal," which is one inferential step stronger than what a pure nonsignificance result licenses | Per-cohort power curves (effect size vs. power at n_case/n_ctrl, alpha=0.05) using `statsmodels.stats.power` (TTestIndPower); MDE at 80%/90% power per cohort; sensitivity grid over imbalance ratios; a short between-cohort heterogeneity note (I²-style, reusing per-cohort effect sizes already computed in `per_cohort_deg_all.csv`) | **Not started** | New script `scripts/power_analysis/compute_power.py`; unit test asserting power(n=74,74,d=0.8)≈known closed-form value from `statsmodels`; cross-check one hand-computed cell against `pwr` (R) as an independent implementation |
| 2 | Single DE method (Welch's t-test only) | `02_meta_analysis_deg.py`, one method, applied uniformly after per-cohort normalisation (size-factor for raw counts, log2-only for 2 "already normalised" cohorts) | DESeq2, edgeR, limma-voom added per-cohort wherever the cohort's own data type permits (raw integer counts for DESeq2/edgeR; log-ratio or voom-transformed for limma); explicit per-cohort eligibility table (e.g. GSE185011's FPKM and GSE184050's "normalized counts" are **not** valid DESeq2/edgeR inputs — raw counts were never retained for those two cohorts in `data/raw/`, confirmed by file inspection); record model formula/normalisation/software version per run | **Not started** (environment confirmed feasible: WSL R 4.1.2 + BiocManager + internet access to Bioconductor, but DESeq2/edgeR/limma are not yet installed) | New script `scripts/differential_expression/run_{deseq2,edger,limma_voom}.R` per cohort; a schema test asserting every output row has {gene, log2FC, pvalue, padj, method, cohort, n_case, n_ctrl, model_formula}; a numerical cross-check that Welch's-vs-DESeq2 log2FC are positively correlated on a shared raw-count cohort (sanity, not identity) |
| 3 | Cell-composition confounding (whole blood, not PBMC) | None | CIBERSORTx preferred / xCell+LM22+neutrophil-surrogate (FCGR3B/CXCR2/CSF3R) fallback per the review's own pre-authorized path; PCA on composition matrix; investigate (not assume) PC1-3 as DE covariates; before/after comparison | **Blocked on a user decision for the CIBERSORTx path** (needs an external account/license — see `docs/technical_audit.md` §5.1); **the disclosed fallback (xCell/LM22 + neutrophil surrogate score) is not blocked** and should be the default starting implementation | New script `scripts/deconvolution/run_xcell_lm22_fallback.R` + `score_neutrophil_surrogate.py`; test: known high-neutrophil synthetic sample scores high on the surrogate; collinearity diagnostics (VIF) before accepting any PC as a covariate, with an explicit written decision log entry if covariate adjustment is judged underpowered/unstable for a given cohort size |
| 4 | Clinical covariates (age/sex/BMI/HbA1c/duration/treatment/complications) | `01_parse_cohorts.py` extracts diagnosis + cohort only; a direct grep of each cohort's `series_matrix.txt.gz` (this audit, see `docs/technical_audit.md` §2.4) found: GSE153315 (age, gender), GSE184050 (age, Sex), GSE181143 (Sex only, no age found in series matrix), GSE221521/GSE114192/GSE154881/GSE185011/GSE280402 (no age/sex/BMI/HbA1c fields found in series matrix — may exist in supplementary files not yet parsed, esp. GSE221521's `.xls` and GSE114192's per-GSM extracted tar) | A real per-cohort metadata-availability table (S1); extend `01_parse_cohorts.py` metadata extraction for the 2-3 cohorts where age/sex are confirmed available; do NOT impute for the rest; use age/sex as covariates only where n permits | **Partial** (field *existence* now audited; extraction code not yet written) | New test: schema test on extended `_meta.csv` outputs (nullable but never fabricated columns); S1 table generated programmatically from the same extraction code (no hand-typed numbers) |
| 5 | Parallel pooled comparison (ComBat-seq) | None; current design deliberately avoids pooling (documented rationale already in manuscript §2.4) | Add ComBat-seq pooled run as a **secondary, clearly labelled sensitivity analysis**; quantify DEG-count/overlap/large-cohort-dependence vs. the primary per-cohort+Stouffer result | **Not started** | New script `scripts/meta_analysis/pooled_combat_seq.R`; test: a synthetic 2-batch dataset with a known planted batch effect is visibly reduced post-ComBat-seq (standard package-level sanity check, not a novel statistical claim) |
| 6 | Candidate selection / biotype classification correctness | Manuscript's own Table 2 (confirmed by direct read, see `docs/technical_audit.md`) already separates "protein-coding" vs "lncRNA" vs "lncRNA (pseudogene)" per row, and already includes ENSG00000261799 (the lowest-padj gene) rather than excluding it. This is materially closer to compliant than Issue 6's framing suggests. Gap: only 3 annotation fields exist (gene_id/symbol/biotype) — no chromosome, description, sub-biotype (antisense/intergenic/intronic/sense-overlapping), or transcript info; candidate-list size (9-10 genes) has no written, pre-specified selection rule | Richer GTF parsing (add seqname/start/end/strand/gene description where GENCODE provides it); a deterministic sub-biotype classifier (antisense = overlaps a protein-coding gene on the opposite strand; intronic = fully contained in an intron; etc., using the GTF's own transcript/exon records, not a guess); a pre-specified, written selection rule (e.g. "all genes with uncorrected meta p<0.001 AND tested in >=3 cohorts AND >=75% concordance") applied mechanically, not by hand-picking | **Partial** (biotype-separated table exists; richer annotation + sub-biotype + pre-specified rule do not) | Unit tests on the sub-biotype classifier against a handful of hand-verified genes (e.g. a known antisense lncRNA, a known intergenic lncRNA) before trusting it on the full candidate list |
| 7 | Motif analysis (HOCOMOCO) overclaiming | Real HOCOMOCO v11 PWM scan already implemented (`04_motif_analysis.py`); manuscript text already contains the "generates hypotheses, not evidence of actual regulatory interactions... requires ChIP-seq/ATAC-seq/reporter assays" caveat almost verbatim in §2.6/§3.4/Discussion. This issue is **already substantially addressed** in the current manuscript text. | Report motif-positive genes split explicitly by biotype in the table itself (currently one flat table mixing coding + non-coding genes); re-run after the Issue 6 candidate-list correction (new candidates may appear, e.g. if the pre-specified rule changes the list) | **Partial** (science + caveat language real and already present; table formatting/biotype split + re-run against the corrected candidate list pending) | Re-run `04_motif_analysis.py` against the final candidate list and diff against the current `promoter_motif_hits.csv`; no new validation strategy needed beyond what already exists |
| 8 | Wang et al. panel replication (3 transcripts) | Real, already distinguishes gene-level match (CHCHD2/GRINA via GSE280402 raw ENST data) from the structurally-unreplicable StringTie ID (MSTRG.90147.1); manuscript already states this is a *partial*, not comprehensive, check, from one cohort only | Investigate whether any *other* cohort (not just GSE280402) retains transcript-level or exon-level resolution; assess (do not assume) whether raw FASTQ exists publicly for a feasibility check on re-assembling toward MSTRG.90147.1 (likely infeasible — StringTie transcript IDs are run-specific by construction — but the review asks this be *investigated*, not presumed) | **Partial** (existing single-cohort check is sound; "additional datasets" / "raw-read reprocessing feasibility" investigation not yet done) | Document findings either way in `docs/decision_reports/wang_panel_feasibility.md` — this is primarily an investigation/documentation task, not new statistical code |
| 9 | Functional enrichment (GO/Reactome/KEGG/GSEA) | None | GO + Reactome enrichment on the reproducible coding intersection; separate, cautious treatment of lncRNA genes (no direct pathway database support — use co-expression/genomic-context evidence only, explicitly labelled exploratory); correct background gene universe (the 39,541-gene tested set, not the whole genome) | **Not started**; `gseapy` not yet installed (pip install, confirmed reachable) | New script `scripts/enrichment/run_go_reactome.py`; test: a known housekeeping-gene-heavy mock list enriches for an expected GO term (sanity check of the wrapper, not a claim about T2D biology) |
| 10 | Supplementary tables S1-S14 | Rough, informal analogues of parts of S2 (`meta_analysis_deg_*.csv`), S6 (`per_cohort_deg_all.csv` carries per-cohort log2FC/concordance), S12 (`promoter_motif_hits.csv`) already exist as pipeline outputs, just not packaged/labelled as formal "S#" supplementary tables | Programmatic generation of all 14 tables listed in Part 2 Issue 10, each traceable to a specific script, none hand-typed | **Partial** (3 of 14 have an informal precedent; 11 need new analyses to exist before the table can be built at all — table generation itself is the easy part once the underlying analysis exists) | A single `scripts/reporting/build_supplementary_tables.py` that only ever reads already-computed CSVs/JSON and never computes a number inline — enforced by a test that greps the script for forbidden inline-statistic patterns |
| 11 | Neutral scientific framing | Abstract/Conclusions already report the actual (null) result rather than fabricating a positive one — this is good — but phrasing like "do not produce a consistent, statistically significant signal" in the Conclusions is close to, without quite crossing into, "biological absence" language the review (Issue 15) separately warns against | Reframe the research question per the review's own suggested wording ("Does a method-optimized, cell-composition-adjusted cross-cohort analysis identify reproducible coding and non-coding transcriptomic signals associated with T2D?"); this reframing can only be finalised **after** the new methods (Issues 2-5) actually run, since the honest answer may change | **Not started** (manuscript rewrite is a Part 9/11 deliverable, gated on the analysis existing) | Human-reviewable: a side-by-side diff of old vs. new abstract wording, checked against the actual final result table before being finalised |
| 12 | Positive control | None | Identify a published, cross-cohort-validated T2D whole-blood signature (candidate to investigate: Tkachenko et al.'s own 5-gene "consistent" set is *not* independently validated by a third party, so is not itself a valid positive control — a genuinely external, independently-replicated signature must be located and its provenance checked before use) | **Not started** — literature search for a suitable positive-control gene set has not yet been performed | New script `scripts/validation/positive_control.py`; explicit failure-mode reporting (sensitivity/platform/mapping/power) if the control is not recovered, per the review's own instruction not to claim adequate sensitivity otherwise |
| 13 | Replication-criterion (Stouffer) benchmarking via simulation | None | Simulate synthetic multi-cohort data varying effect-size heterogeneity, directional disagreement, missingness, sample-size imbalance, and large-cohort dominance; report FPR/power per scenario | **Not started** | New script `scripts/simulations/benchmark_stouffer.py`; documented seed + iteration count; a built-in correctness test (under a null-effect simulation, observed FPR should track the nominal alpha within Monte Carlo error for the chosen iteration count) |
| 14 | Leave-one-cohort-out (LOCO) analysis | None (the existing meta-analysis always uses all 8 cohorts) | 8 LOCO re-runs of the *existing* Stouffer pipeline (and, once built, of each new DE method); track effect-size/significance/rank drift; report coding/non-coding separately | **Not started**, but mechanically straightforward given `02_meta_analysis_deg.py` already operates over an explicit cohort list that can trivially be subset | New script `scripts/meta_analysis/leave_one_cohort_out.py` that calls the existing meta-analysis function 8 times; test: dropping a cohort that contributed a "3-cohort-only" gene should correctly drop that gene from the LOCO run's eligible set (min_studies=3 enforcement) |
| 15 | Accurate conclusions | Largely honest already (real null result reported, not suppressed); the identified risk is the Conclusions section's phrasing (see Issue 11) plus any new overclaiming risk introduced by the *new* analyses (e.g. not calling a recovered positive control "proof of adequate power" if only one of several checks passes) | Rewrite Discussion/Conclusions only after all new results exist, explicitly checking each claim against the "never claim..." list in Part 8 | **Not started** (gated on all upstream analyses) | A final read-through checklist cross-referencing every Conclusions sentence against its supporting table/figure number, performed as the last step before manuscript finalisation |
| Hobotnica (Part 3) | Not reviewed, not implemented | Clone and read `lab-medvedeva/Hobotnica-main` first; implement signature generation (4 methods × 5 lengths), H-score + empirical permutation p-values (10k-100k, BH-corrected within cohort, no p=0 reported), pre-specified selection rule, covariate negative controls (sex/age) | **Not started** — repository confirmed reachable (`github.com` returns HTTP 200) but not yet cloned/read | A wrapper-level test reproducing the Hobotnica repo's own documented example/test case (if one exists) before trusting it on real data |
| Pre-registration (Part 4) | None | `protocol/analysis_protocol.md` (dated, clearly retrospective-for-original/prospective-for-new-decisions) + `protocol/deviation_log.md`; no false OSF-registration claim | **Not started** | Human review of the protocol wording before any claim of "pre-registered" appears in the manuscript |
| Repository engineering (Part 5) | Flat script layout, no tests, no `docs/`, working Nextflow for the original 5 steps | Restructure per Part 5.2 (adapted to what's real), extend Nextflow (Part 5.3), add automated tests (Part 5.4) | **In progress** (`docs/` created this session; branch/tests/restructure pending — see roadmap) | Each new component ships with >=1 automated test per Part 5.4's own requirement, enforced as a checklist item before that component is marked done |

---

## Cross-cutting observations

1. **The original analysis is not fabricated.** Every number independently
   reconciled in `docs/technical_audit.md` §2.4 matched across the manuscript,
   `RESULTS_SUMMARY.md`, and the raw run logs. The review's criticisms are entirely
   about methodological breadth/rigor and interpretive caution, not about invented
   results. This changes the risk profile of the revision: the main danger is
   *scope creep without re-verification*, not *correcting fraud*.
2. **Several "required improvements" are partially pre-empted by work already in
   the manuscript** (Issues 6, 7, 8 especially) — the gap is narrower than the
   review's prose alone would suggest once the actual document is read closely.
   This should be stated plainly to Dr. Medvedeva in any response-to-review cover
   note: "already addressed in the submitted version" vs. "newly addressed in this
   revision" are different claims and must not be conflated.
3. **Three items are genuinely blocked on a decision only the author/user can make**
   (CIBERSORTx credentials, GitHub remote/publication, OSF registration) — these are
   tracked in `docs/technical_audit.md` §5 and will each get a one-page decision
   report before this agent proceeds past their disclosed fallback.
4. **Nothing here requires discarding the existing pipeline.** Every new analysis is
   additive (new scripts/processes consuming the same `data/processed/` inputs or
   the existing `data/tables/` outputs); the original 5-script pipeline and its
   outputs are preserved untouched per Part 5.2.

---

# Addendum (2026-11-11): reconciliation against the verbatim review

The review text was supplied directly by the author later the same day and is now
stored verbatim at [`docs/review/medvedeva_review_2026-11.md`](review/medvedeva_review_2026-11.md),
resolving the gap noted in `docs/technical_audit.md` §1. The table above was built
from the master instruction's 15-item restatement, which proved **faithful in
substance** — no criticism was missed or invented. The verbatim review does,
however, supply concrete parameters the restatement generalised, and differs from
it in a few places that matter. Where they differ, **the verbatim review governs**.

## A. Where the verbatim review is more specific (now adopted)

| Item | Concrete value from the verbatim review | Consequence for this project |
|---|---|---|
| Signature lengths (Phase 1.2) | N = 50, 100, 200, 500, and the full padj<0.05 set | As assumed. No change. |
| Hobotnica permutations (Phase 3.2) | 10^4–10^5 random gene sets of matched length; BH within cohort | As assumed. No change. |
| Nested CV threshold (Phase 3.4) | "use nested CV where **n ≥ 30 per group**" | Newly actionable: only **3 of 8 cohorts qualify** — GSE221521 (74/50), GSE181143 (55/75), GSE114192 (52/36). GSE184050 (25/33) fails on its case arm; GSE153315 (20/10), GSE280402 (8/8), GSE154881 (5/5), GSE185011 (5/5) all fail. So Hobotnica signature selection is **explicitly exploratory for 5 of 8 cohorts**, and must be labelled as such per the review's own instruction. |
| Deconvolution reference tiers (Phase 2.1) | Tier 1: custom CIBERSORTx matrix from a single-cell whole-blood atlas incl. neutrophils/monocytes/T/B/NK/DCs, **≥3 cells per type**. Tier 2: **xCell 2.0** with custom reference. Tier 3 (fallback): LM22 + neutrophil surrogate (FCGR3B/CXCR2/CSF3R), flagged approximate. Explicitly **"Not LM22 or PBMC matrices (no neutrophils)"** for the preferred route. | The CIBERSORTx decision report has been updated to reflect the real 3-tier order; xCell **2.0** (not plain xCell) is the tier-2 target. Also note the review's "no PBMC matrices" instruction collides with a data fact this revision found independently: **GSE185011 is itself a PBMC cohort** (see `docs/data_quality_report.md` §3) — a point the review did not have. |
| Covariate model form (Phase 2.3) | PCA on the proportion matrix, retain first **2–3 PCs**, e.g. `~ Condition + PC1 + PC2` | Adopted as the concrete model form. |
| Batch-effect prohibition (Phase 1.3) | "**no `removeBatchEffect` before formal testing**" | Explicit prohibition now recorded; the DE harness takes covariates into the design matrix, never pre-residualised expression. |
| Cross-cohort overlap statistics (Phase 4.1) | **Pairwise Jaccard and hypergeometric tests**; compare quality-selected vs. single-method baseline | Newly specified; replaces the vaguer "overlap between approaches". |
| Per-method reporting (Phase 4.4) | A per-method table of reproducible genes and best padj — "if none yields reproducibility, the null is robust to method choice" | This is the single most important deliverable of the whole revision: it is what converts a one-method null into a method-robust claim. |
| Motif reporting (Phase 5.2) | Report by biotype, "noting that the strongest support is for a coding gene (**TPCN1**), not an lncRNA" | The review states the conclusion it expects the biotype-split table to support; our Table 3 data already matches (TPCN1 ×3 motifs incl. PPARA/NR1H4/VDR; SIGLEC17P ×1; ZBED3 ×1). |

## B. Where the master instruction went *beyond* the review (superset, retained)

- **Supplementary tables.** The verbatim review asks for **six**: S1 covariate
  availability, S2 H-scores/p-values for all method × length combinations, S3
  deconvolution proportions and PCs, S4 candidate effects before/after adjustment,
  S5 overlap and concordance per method, S6 candidate biotype breakdown. The master
  instruction expanded this to **fourteen** (S1–S14), adding power/MDE,
  positive-control, pooled-vs-independent, LOCO, motif, enrichment, and simulation
  tables. The superset will be produced, but the revised manuscript's supplementary
  index will **explicitly map the review's own S1–S6 onto the expanded numbering**
  so Dr. Medvedeva can find each item she asked for by her own label. (Mapping:
  her S1→S1; S2→S3; S3→S4; S4→S5; S5→S6; S6→S7 in the expanded scheme.)
- **Pre-registration.** The master instruction treats Part 4 (protocol +
  deviation log) as mandatory. Dr. Medvedeva's own covering note is explicitly
  ambivalent: *"Personally I'm not sure about the preregistration but you may
  consider it."* Resolution: produce the dated protocol and deviation log anyway
  (they are cheap, they are Phase 0.1 of her own Part 2, and they make the
  exploratory/confirmatory split auditable), but **do not** register on OSF and
  **do not** describe the study as "pre-registered" anywhere. The protocol will be
  labelled a *dated revision protocol*, which is what it honestly is given the
  original analysis is already complete.
- **Phases 0.3 / 0.5 (newly explicit).** The review requires pre-specifying *both*
  outcome branches before looking (positive branch: effect sizes, concordance,
  composition sensitivity, enrichment, biotype breakdown; null branch: power/
  upper-bound analysis and method-robustness table), and declaring that per-cohort
  method selection is exploratory while cross-cohort replication is confirmatory,
  "with explicit acknowledgment that the two are not fully independent." Both are
  now protocol requirements, not optional framing.

## C. One correction to the table above

Row 6 (candidate selection) stated that the manuscript "already includes
ENSG00000261799 rather than excluding it." That is true of **Table 2** but misses
the reviewer's actual point, which is sharper: ENSG00000261799 is the
**lowest-padj gene in the entire analysis (padj = 0.126)** yet is absent from the
**named six-candidate set** that the Abstract, Discussion and Conclusions all
discuss (EPHA2, TPCN1, ZBED3, GABPB1-AS1, SIGLEC17P, LINC02044). So the top-ranked
gene appears in a table but is silently dropped from every piece of narrative
text — which is exactly the post-hoc-selection pattern the review objects to. The
corrected position: **the named candidate set is not reproducible from any stated
rule**, and Stage 3's pre-specified selection rule must either include
ENSG00000261799 or state explicitly why an unnamed lncRNA locus with the best padj
is excluded.

## D. Editorial items (review item 10) — verified

Done and documented separately in [`docs/editorial_issues.md`](editorial_issues.md).
Summary: "publically" (1 occurrence) and the reference-numbering collision are
**confirmed and diagnosed**; "1kachenko" and duplicated affiliations are
**verifiably absent from every copy of the manuscript on this machine** (full OOXML
package searched, not just body paragraphs) and need the author to confirm which
copy was reviewed. Five **additional** defects were found during that verification,
including one factual error: the Abstract claims "**All three** Wang et al. panel
transcripts could be matched to known genes," which contradicts the manuscript's own
Results §3.5 and Conclusions (only two are mappable; MSTRG.90147.1 explicitly is
not).

## E. The reviewer's own conditions on AI assistance

The review's closing "note on execution" explicitly sanctions AI coding agents for
this work and attaches three conditions, which are hereby adopted as binding
project requirements:

1. "every agent-generated script should have a **human-reviewed test and a
   documented expected output**";
2. "**scientific judgments such as deconvolution reference construction and
   covariate choice should remain with the authors**";
3. "the assistance should be **disclosed in the Methods or acknowledgements** in
   line with the target journal's policy."

Condition 2 is why `docs/decision_reports/` exists and why the GSE185011 PBMC
finding was escalated rather than resolved in-session. Condition 1 is why Stage 2
shipped with `tests/test_welch_equivalence.R` before any of its output was used.
Condition 3 will be satisfied by `docs/ai_assistance_disclosure.md` (Stage 11),
drafted for the author to check against the target journal's actual policy.
