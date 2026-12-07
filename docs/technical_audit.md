# Technical Audit — T2D Blood lncRNA Meta-Analysis

Date: 2026-11-11
Auditor: AI-assisted (Claude Code), reviewed against repository state at commit `2a9cf4b`
Scope: PART 15 "first action" deliverable — repository, manuscript, and environment
inspection performed *before* any new analysis code was written. No existing file has
been modified or deleted as part of this audit.

---

## 1. Source materials located

| Material | Status | Location |
|---|---|---|
| Original manuscript ("Manuscript-FINAL (2).docx") | **Found** — user copied it into the project root during this session | `Manuscript-FINAL (2).docx` |
| Older manuscript draft | Found (superseded by the above; retained for diff/history purposes, not used as the source of truth) | `Manuscript.docx` |
| Supervisor's review ("Pasted markdown(5).md") | **Resolved later the same day.** Not present anywhere on disk (Downloads, Desktop, Documents, project root all searched by name and by content fingerprint "Medvedeva"/"pasted"), but the author pasted the full text directly into the revision session on 2026-11-11; it is now stored verbatim in the repository. It comprises a covering email, Part 1 (15 numbered criticisms), Part 2 (Phases 0–7 of proposed improvements) and a closing note on AI-assisted execution. Diffed against the master instruction's own 15-item restatement: **faithful in substance**, but the verbatim text carries concrete parameters the restatement generalised (nested-CV threshold n≥30 per group, ≥3 cells per cell type, xCell **2.0**, `~Condition+PC1+PC2`, Jaccard+hypergeometric overlap tests, a **six**-item rather than fourteen-item supplementary-table list, and an explicitly *ambivalent* stance on pre-registration). Full reconciliation in the `docs/scientific_gap_analysis.md` addendum. | `docs/review/medvedeva_review_2026-11.md` |
| Remote repository `github.com/usamamanzoor1121-pixel/t2d-blood-lncrna` | Not configured as a git remote in the local repo (`git remote -v` is empty). The manuscript's own Data Availability section claims this repo is public and holds "all code, data, tables, figures, reference files" — **this claim is currently false for the local working copy** (no remote is wired up, and the user has not authorized any push). This must be reconciled before the revised manuscript repeats the claim: either configure the remote and actually push post-approval, or soften the sentence to describe the local reproducibility path accurately. |
| Git history | 6 commits on `main`, clean working tree except untracked `PROJECT_CLEANUP/`. No branches other than `main`. No tags. |

**Author list discovery**: The located manuscript's title page lists three authors — Usama
Manzoor (1), Ayesha Khalid (2), and **Yulia A. Medvedeva (3)**. "Dr. Yulia Medvedeva" is
therefore a co-author acting in a supervisory/reviewer capacity, not an external journal
reviewer. This matters for how the revision is framed (an internal pre-submission
revision cycle, not a response-to-reviewers letter) and should be confirmed with the
user before the revised manuscript's cover materials are drafted.

---

## 2. Repository inventory

```
T2D_lncRNA_Standalone/
├── 00_fetch_reference.py        GENCODE v44 GTF download + gene_id/symbol/biotype tables
├── 01_parse_cohorts.py          8 cohort-specific parsers -> harmonised {gene x sample} matrices
├── 02_meta_analysis_deg.py      Per-cohort Welch's t-test + Stouffer's inverse-normal meta-analysis
├── 03_report_top_hits.py        Top-hit logging, literature-candidate check, Wang et al. panel check
├── 04_motif_analysis.py         HOCOMOCO v11 promoter scan (Ensembl REST + hand-rolled PWM scorer)
├── 04b_motif_scan_remaining.py  Retry helper for 3 genes whose REST fetch originally timed out
├── 05_generate_figures.py       4 static matplotlib figures
├── main.nf / nextflow.config    5-process DSL2 pipeline wrapping scripts 00/01/02+03/04/05
├── setup_env.sh                 WSL venv bootstrap (Python 3.10.12, pinned requirements.txt)
├── install_nextflow.sh / run_nextflow.sh / nextflow (binary)
├── requirements.txt             6 direct deps (pandas/numpy/scipy/statsmodels/matplotlib/requests) + transitive pins
├── README.md, RESULTS_SUMMARY.md, LICENSE (MIT)
├── Manuscript.docx, Manuscript-FINAL (2).docx
├── PROJECT_CLEANUP/              Disk-space cleanup record (2026-10-02) — deleted venv/ and Nextflow work/ caches only; data/ and manuscript untouched. Not a scientific artifact.
└── data/
    ├── raw/            8 cohort subdirectories, real downloaded GEO supplementary files, 231 MB total — see §4
    ├── processed/      8 × (_expr.csv, _meta.csv) harmonised matrices, 80 MB
    ├── reference/      GENCODE GTF (49.7 MB), ENSG->symbol, symbol->biotype, HOCOMOCO v11 MEME motifs, 3 cached promoter FASTAs, Ensembl REST query cache
    ├── tables/         DEG/meta-analysis CSVs (all-gene, lncRNA, protein-coding, per-cohort), promoter_motif_hits.csv, plus one stray `meta_analysis_deg_lncRNA_partial.csv` (a superseded partial-run artifact, 1.9 KB — candidate for removal/archival, not deletion, during the "preserve original" step)
    └── figures/        4 PNGs (Fig1-4), referenced by RESULTS_SUMMARY.md
```

No `tests/` directory exists anywhere in the repository. No CI configuration
(`.github/workflows`, etc.) exists. No `docs/` directory existed before this audit.

### 2.1 What each script actually does (verified by reading, not by docstring alone)

- **`00_fetch_reference.py`** — downloads the real GENCODE v44 GTF (curl, retried),
  parses `gene` records only (not transcript/exon), builds two lookup CSVs. Biotype
  classification is GENCODE's own `gene_type` field verbatim — no heuristic name
  filtering. This already satisfies the *mechanism* the review asks for in Issue 6
  ("Annotate every gene using GENCODE v44"); what's missing is the *richer* per-gene
  fields Issue 6 also asks for (chromosomal location, gene description, sub-biotype,
  transcript information) — the current table has exactly 3 columns (gene_id, symbol,
  biotype).
- **`01_parse_cohorts.py`** — eight hand-written, cohort-specific parsers. Each one
  reads a real supplementary file already present in `data/raw/<ACC>/` and a real
  `series_matrix.txt.gz` for sample-level metadata, applies the documented per-cohort
  exclusion logic (TB status, complication subgroup, baseline-only, etc.), and writes
  `{gene x sample}` expression + a minimal `{sample_id: diagnosis, cohort}` metadata
  table. **Metadata captured is diagnosis + cohort only** — no age/sex/BMI/HbA1c/
  duration/treatment columns are extracted even where the source series matrix has
  them (confirmed directly for GSE153315 and GSE184050, which do carry `age`/`Sex` in
  `!Sample_characteristics_ch1`; see `docs/data_quality_report.md` for the per-cohort
  breakdown). This is the central gap behind Issue 4.
- **`02_meta_analysis_deg.py`** — exactly one DE method (Welch's t-test via
  `scipy.stats.ttest_ind(equal_var=False)`) on log2-scale data (size-factor normalised
  for raw-count cohorts, log2-only for the two cohorts flagged `ALREADY_NORMALISED`).
  Stouffer's weighted-Z combination (weight = sqrt(n_total), sign = sign of the
  cohort's t-statistic) + a concordance-discounted effect size + BH-FDR across the
  39,541 genes tested in >=3 cohorts. This is a complete, internally consistent
  implementation of *one* method end-to-end — the gap is breadth (Issue 2: 3 more
  methods), not correctness of what's there.
- **`03_report_top_hits.py`** — pure reporting/logging (stdout only, no new files
  except re-reads of existing tables); checks three fixed literature gene lists and
  the Wang et al. panel. **Internal inconsistency found**: the module docstring/inline
  comment claims the Wang transcript IDs "cannot be recovered from symbol-level data"
  and that "a true replication check would require re-parsing GSE280402 at transcript
  level," immediately followed by code that *does* exactly that re-parse against
  `data/raw/GSE280402/counts.tsv.gz` (the raw, pre-collapse transcript-level file).
  The code is correct; the comment is stale/self-contradicting and should be fixed in
  the revision for internal consistency, not because the science is wrong.
- **`04_motif_analysis.py` / `04b_motif_scan_remaining.py`** — a genuinely hand-rolled
  PWM scanner (log-odds against a 0.25/0.25/0.25/0.25 background, both strands,
  score reported as a fraction of each motif's own max achievable score) against the
  real HOCOMOCO v11 MEME-format motif file (732 KB, already downloaded) and real
  Ensembl REST-fetched promoter sequences (cached as `.fa` files for 3 genes that
  needed the `04b` retry path). This is a real, defensible, if minimal,
  implementation — not a stub. Only 9 genes were ever scanned (the top exploratory
  candidates), which is consistent with the manuscript's own stated scope but should
  be revisited once Issue 6's biotype-corrected candidate list is finalised.
- **`05_generate_figures.py`** — 4 real matplotlib figures computed directly from the
  already-produced tables (no fabricated numbers; e.g., the QQ-plot genomic-inflation
  λ is computed in the same function that draws the plot, not hard-coded).

### 2.2 Nextflow pipeline

`main.nf` (DSL2, 5 processes: `FETCH_REFERENCE → PARSE_COHORTS → META_ANALYSIS →
TOP_HITS_REPORT → MOTIF_ANALYSIS → GENERATE_FIGURES`) is real and was validated
end-to-end at least once (`data/pipeline_report.html`/`pipeline_timeline.html` exist,
17m40s, 0.6 CPU-h, per README/manuscript). It currently has **no**: per-process
resource declarations beyond a flat global 2 CPU/4 GB, no container/conda directive
(relies on whatever `python3` is on `$PATH`), no explicit versioning/seed-recording
step, and obviously none of the 10+ new processes Part 5.3 asks for (deconvolution,
Hobotnica, power analysis, positive control, enrichment, simulation, LOCO, pooled
comparison, supplementary-table generation). Extending it is additive — the existing
5-process graph does not need to be broken to add new, independent downstream
branches.

### 2.3 Dependency/environment reality (probed directly this session, not assumed)

| Need | Status |
|---|---|
| Windows-native Python | 3.13.14, has `python-docx`; **lacks** `pydeseq2`, `gseapy`, `anndata`, `rpy2` |
| WSL Python | 3.10.12 — the environment the original pipeline was actually built for (per README) |
| WSL R | 4.1.2, has `BiocManager` + `statmod` only. **DESeq2, edgeR, limma are NOT installed.** |
| WSL internet access | CRAN (`cloud.r-project.org`) and Bioconductor both return HTTP 200 — installable. `ftp.ebi.ac.uk` (GENCODE's own host) timed out on this probe, but the GTF is already cached locally from a prior successful run, so this is not currently blocking. |
| Windows-side internet | `github.com`, `pypi.org`, `cibersortx.stanford.edu`, `osf.io` all return HTTP 200. |
| Docker | **Not installed** (`docker: command not found`, both Windows and WSL). This forecloses the official CIBERSORTx Docker route. |
| CIBERSORTx | Reachable as a *website*, but it requires account registration + a personal license token + (for the Docker/token API path) explicit per-run submission; there is no way for this agent to "just use" it without the user creating an account and providing credentials, and its license restricts redistribution of outputs in some contexts. **This is a decision point for the user, not a silent substitution** — flagged in the gap analysis and `docs/decision_reports/` (to be created). |
| R deconvolution/enrichment packages (xCell, immunedeconv, GSVA, fgsea, GEOquery) | None installed; all would need a fresh `BiocManager::install()`/CRAN pass (feasible given confirmed internet access, but will take real wall-clock time and should be scheduled, not assumed instantaneous). |
| Hobotnica reference implementation | `github.com/lab-medvedeva/Hobotnica-main` is reachable; not yet cloned or inspected line-by-line. **Next concrete step before writing any Hobotnica wrapper** (per Part 3's own explicit instruction to read the implementation before wrapping it). |

### 2.4 Data reconciliation against the manuscript (Part 6 requirement)

Per-cohort sample counts were re-derived directly from the committed run logs
(`logs_parse_final.txt`, `logs_meta_final.txt`) and cross-checked against both the
manuscript's Table 1 and `RESULTS_SUMMARY.md`:

| Accession | Manuscript Table 1 (T2D/Control) | Log-verified `01_parse_cohorts.py` output | Match |
|---|---|---|---|
| GSE221521 | 74/50 | 74 T2D, 50 Control (124 total) | ✅ |
| GSE280402 | 8/8 | 8 T2D, 8 Control (16 total) | ✅ |
| GSE154881 | 5/5 | 5 T2D, 5 Control (10 total) | ✅ |
| GSE153315 | 20/10 | 20 T2D, 10 Control (30 total) | ✅ |
| GSE185011 | 5/5 | 5 T2D, 5 Control (10 total) | ✅ |
| GSE184050 | 25/33 | 25 T2D, 33 Control (58 total) | ✅ |
| GSE181143 | 55/75 | 55 T2D, 75 Control (130 total) | ✅ |
| GSE114192 | 52/36 | 52 T2D, 36 Control (88 total) | ✅ |
| **Total** | **244/222 = 466** | **244/222 = 466** | ✅ |

Headline statistics also reconcile exactly: logs report "Meta-analysis significant
genes (padj<0.05, all biotypes): 0 / 39,541", "lncRNA genes ... 7,393, significant: 0",
"Protein-coding genes ... 19,178, significant: 0" — matching the manuscript's Results
§3.1 and Abstract verbatim. **No numerical discrepancy was found between the
manuscript, RESULTS_SUMMARY.md, and the actual logged pipeline output.** This is a
materially different situation from a typical "fabricated-results" audit: the existing
numbers appear to be real, reproducible outputs of the code as written. The scientific
criticisms in the review are about methodology and scope, not about fabrication —
this changes the revision's job from "find and fix fake results" to "extend a real,
narrow analysis into a more robust and complete one, and re-check whether the original
narrow result survives."

One genuine inconsistency *was* found and is logged in `docs/data_quality_report.md`:
the stray `data/tables/meta_analysis_deg_lncRNA_partial.csv` (timestamped 15:42, more
than 4 hours before the final `meta_analysis_deg_lncRNA.csv` at 20:02) is a leftover
from an interim 7-cohort run, superseded before the manuscript was written, but never
deleted. It is harmless (not referenced by any script or document) but should be
moved to an `analysis/original/` provenance folder rather than left in `data/tables/`
where a future script could `glob("*lncRNA*")` and accidentally ingest it.

---

## 3. What is already correctly implemented vs. what the review actually requires

See `docs/scientific_gap_analysis.md` for the full 15-row mapping table. Summary:

**Already real and defensible, keep as-is / extend rather than replace:**
- GENCODE v44 full-annotation biotype classification (Issue 6's core mechanism)
- Per-cohort (not pooled) design philosophy, explicitly justified as more conservative (Issue 5's primary analysis)
- Stouffer's weighted-Z meta-analysis with concordance discounting (Issue 13's subject, not yet benchmarked)
- HOCOMOCO v11 real PWM scanning with explicit non-overclaiming language already in the manuscript text (Issue 7's framing is already mostly right; needs biotype separation + formal ChIP-seq/ATAC-seq/reporter-assay caveat strengthening)
- Honest "0 genome-wide-significant genes" framing with a QQ-plot calibration check (directly supports Issue 1's "don't confuse nonsignificance with absence" concern, though the current conclusions language still occasionally drifts toward stronger claims than the data support — flagged in Issue 15)
- Wang et al. panel check already distinguishes gene-level matching from novel-assembly-ID non-replicability (Issue 8's core distinction already drawn)

**Entirely missing, require new computational work:**
- DESeq2 / edgeR / limma-voom (Issue 2)
- Any cell-composition deconvolution (Issue 3)
- Any clinical-covariate extraction or adjustment (Issue 4)
- Any pooled/ComBat-seq comparison analysis (Issue 5)
- Hobotnica integration of any kind (Part 3)
- Power analysis / MDE calculations (Issue 1)
- Positive-control analysis (Issue 12)
- Replication-criterion simulation/benchmarking (Issue 13)
- Leave-one-cohort-out analysis (Issue 14)
- Functional enrichment (GO/Reactome/GSEA) (Issue 9)
- Formal pre-registration/deviation-log documents (Part 4)
- Automated tests of any kind (Part 5.4)
- Most of the 14 supplementary tables (Issue 10) — only rough analogues of S2/S6/S12 exist today, informally, as the existing CSVs

**Partially implemented, needs correction/extension, not a rebuild:**
- Biotype annotation richness (have biotype; missing chromosomal location/description/sub-biotype/transcript info) (Issue 6)
- Candidate list correctness (the manuscript's own Table 1 already separates protein-coding from lncRNA and already labels SIGLEC17P "lncRNA (pseudogene)" — closer to compliant than Issue 6's framing implies; still needs a pre-specified, non-arbitrary selection rule rather than an evidently hand-picked top-N)
- Motif reporting (real data exists; needs explicit biotype-separated table + strengthened caveat language — likely a documentation/table-formatting task more than new science)
- Wang et al. replication (real partial check exists; Issue 8 asks to also investigate additional datasets and whether raw-read reprocessing is feasible for the StringTie ID — not yet investigated)

---

## 4. Raw data availability (significant finding)

All 8 cohorts' raw supplementary files are **already present on disk**
(`data/raw/<ACC>/`, 231 MB total) from the original work. This means the revised
analysis does **not** need to re-download anything from GEO to re-run or extend the
existing DE step — a materially lower-risk starting position than a from-scratch
reanalysis. GSE114192 additionally has a full per-GSM-sample tar archive already
extracted (`data/raw/GSE114192/extracted/`), which is what per-sample clinical
covariate mining (Issue 4) will need to revisit.

---

## 5. Immediate blockers requiring a human decision (not solved by more engineering)

1. **CIBERSORTx accreditation.** No amount of local engineering substitutes for a
   CIBERSORTx account; this needs the user (or a co-author) to register at
   cibersortx.stanford.edu and decide whether to grant this session any credential,
   or to proceed directly to the disclosed xCell+neutrophil-surrogate fallback the
   review itself pre-authorizes. **Recommendation:** start with the fallback now
   (zero additional dependency beyond CRAN/Bioconductor, already confirmed reachable)
   and treat CIBERSORTx as an optional upgrade if/when credentials are provided —
   this keeps Issue 3 moving without blocking on an external account.
2. **GitHub remote / publication of code.** The manuscript claims a public GitHub
   repo exists; locally, no remote is configured. Needs a user decision on whether,
   when, and under what account to actually create/push it — per Part 12, this
   session will not push without explicit authorization regardless.
3. **OSF pre-registration (Part 4).** Actually registering on OSF is an irreversible,
   externally-visible action tied to a real account — this session will prepare
   `protocol/analysis_protocol.md` and `protocol/deviation_log.md` as real, dated,
   honest documents, but will not claim OSF registration occurred unless the user
   performs it and confirms.
4. **Author-list/affiliation accuracy.** The manuscript lists Yulia A. Medvedeva as
   a named co-author/affiliation — any revision to the author block should be
   confirmed with the user rather than silently altered.

---

## 6. Immediate next steps (engineering, not requiring a decision)

1. Clone and read `lab-medvedeva/Hobotnica-main` before writing any wrapper (Part 3's
   own explicit instruction).
2. Stand up a reproducible WSL R environment with DESeq2/edgeR/limma (+ dependencies)
   via BiocManager — confirmed feasible, not yet started.
3. Create the `scientific-revision-medvedeva` branch (Part 12) before any further
   file changes beyond this audit.
4. Write `docs/data_quality_report.md` (per-cohort clinical-metadata-field inventory,
   expanding on §2.4/§4 above) and `docs/scientific_gap_analysis.md` /
   `docs/implementation_roadmap.md` (this session, see companion files).
