# Code-release readiness audit — NAR Genomics and Bioinformatics

**Why this matters.** NARGAB states: *"The Journal requires all authors, where
ethically possible, to publicly release all data and software code underlying
any published paper **as a condition of publication**"*, and operates *"a strict
open-source policy"* (retrieved 28 November 2026,
`academic.oup.com/nargab/pages/author-guidelines`). NARGAB is therefore not a
target that can be attempted and fixed later: release precedes acceptance.

**Verdict: NOT RELEASE-READY, and the gap is larger than previously recorded.**
Three requirements FAIL, three are PARTIAL, one could not be verified. Nothing
found is irrecoverable; the work is bounded and listed below.

---

## 1. The size of the gap, measured

| | Count |
|---|---:|
| Code files in the working repository (excluding `venv/`, `.git/`, `PROJECT_CLEANUP/`) | 124 |
| Already in the public repository | 11 |
| **Not public** | **113** |

The public repository
(`github.com/usamamanzoor1121-pixel/t2d-blood-lncrna`, MIT) contains the
**original** pipeline only: `00_fetch_reference.py`, `01_parse_cohorts.py`,
`02_meta_analysis_deg.py`, `03_report_top_hits.py`, `04_motif_analysis.py`,
`04b_motif_scan_remaining.py`, `05_generate_figures.py`, plus `main.nf`,
`nextflow.config`, three shell scripts, `requirements.txt`, `README.md`,
`RESULTS_SUMMARY.md`, `LICENSE` and `.gitignore`.

Unpublished code, by directory:

| Files | Directory | Role in the reported analyses |
|---:|---|---|
| 26 | `scripts/manuscript` | manuscript build, numerical gate, consistency gate, audits |
| 15 | `tests` | all 11 stage suites and the 4 R suites |
| 11 | `scripts/enrichment` | GO/Reactome enrichment (Figure 6, Tables 6, S3, S4) |
| 11 | `scripts/meta_analysis` | cross-study synthesis, criterion variants (Figures 1, 2) |
| 11 | `scripts/motif` | promoter motif scan and backgrounds (Figure 7, Table 7) |
| 10 | `scripts/hobotnica` | signature quality, nested CV, cross-cohort transfer (Table 5) |
| 7 | `scripts/stage7` | stability classification and the 1,000-replicate simulation (Figures 3, 4, 5) |
| 5 | `scripts/setup` | environment preparation |
| 4 | `scripts/deconvolution` | xCell cell-composition analysis (§3.4) |
| 4 | `scripts/differential_expression` | the four per-cohort DE methods |
| 2 | `scripts/annotation`, 2 `scripts/lib`, 1 `scripts/metadata`, 1 `scripts/power_analysis` | biotype assignment, shared helpers, cohort metadata, power |

**Every main figure and every main table in the manuscript is produced by code
in that table.** The public repository cannot regenerate any of them.

## 2. Release-readiness matrix

Status values: PASS / FAIL / PARTIAL / NOT VERIFIED. Machine-readable copy in
`submission_readiness_checks.csv` (area = `code release`).

| ID | Requirement | Evidence | Status | Consequence | Corrective action | Owner |
|---|---|---|---|---|---|---|
| CR-01 | All code needed to reproduce the reported analyses is public | 113 of 124 code files unpublished (§1) | **FAIL** | NARGAB submission blocked outright | Publish the revision code to the existing MIT repository, or archive it with a DOI (Zenodo) and cite that | authors |
| CR-02 | The published repository accurately represents the final workflow | public `main.nf` orchestrates the original 5 processes; the revision is a second, larger phase absent from it | **FAIL** | A reader following the public repo cannot reach the manuscript's numbers | Release the revision code and rewrite the public README to describe the two-phase workflow | authors |
| CR-03 | No credentials, tokens or private keys exposed | six secret patterns (private-key blocks, AWS keys, GitHub/Slack tokens, `key=`/`secret=`/`password=` assignments, bearer headers) scanned across every code, config, JSON, Markdown and text file outside `venv/.git`: **zero hits** | **PASS** | — | — | verified here |
| CR-04 | No machine-specific absolute paths exposed | `/mnt/d/T2D_lncRNA_Standalone` in `README.md`, `install_nextflow.sh`, `run_nextflow.sh`, `setup_env.sh` (all already public); `D:\T2D_lncRNA_Standalone` hard-coded in `scripts/manuscript/build_journal_suitability_matrix.py` and in two audit reports. **No `C:\Users\<name>` path anywhere** | **PARTIAL** | Cosmetic; discloses a drive layout, not personal data | Use repo-relative paths. `build_journal_suitability_matrix.py` should resolve `ROOT` from `pathlib.Path(__file__).resolve().parents[2]`, as its sibling scripts already do | minimal fix proposed, §5 |
| CR-05 | No third-party personal data republished | 11 distinct e-mail addresses across 10 tracked files, all inside `europepmc_*.json` reference caches — corresponding-author addresses already printed in the cited papers and served by the public Europe PMC API. The bulk caches (`stage8/external_evidence_cache` 134 files, `stage9/tf_evidence_cache` 24 files) are **gitignored and would not be released** | **PARTIAL** | Low: already public. But the addresses serve no verification purpose | Strip e-mail fields from the cached JSON before release, or release only the derived `reference_audit.tsv` | authors |
| CR-06 | Random seeds documented for all result-affecting randomness | 12 of 14 files using randomness carry an explicit seed. `simulate_criteria.py` draws `np.random.default_rng([MASTER_SEED, seed0, rep])` with `MASTER_SEED` defaulting to 20261111 and CLI-overridable; `motif_core.py` receives `SHUFFLE_SEED` and derives a per-gene, per-replicate stream. **The two files this audit first flagged were false positives of its own regex**, corrected after reading the source | **PASS** | — | — | verified here |
| CR-07 | Software versions and dependencies documented | `requirements.txt` pins 21 packages but says they are the dependencies *"imported by 00-05_*.py"* — the original pipeline. **Nothing documents** the revision's R dependencies (10 R scripts), the Hobotnica package (`.hobotnica_src`, gitignored), `python-docx`, `xlsxwriter`, `pypdf`, or the JDK ≥17 / Nextflow requirement. No `environment.yml`, `renv.lock` or `Dockerfile` exists | **PARTIAL** | An independent researcher cannot construct the revision environment from the repository | Add a revision requirements file and an `renv.lock` (or a documented R package/version list); record the Hobotnica commit or release | authors; a draft is staged in §5 |
| CR-08 | The pinned environment installs from clean | `pip install -r requirements.txt` into a fresh venv on **Python 3.14 fails**: `numpy==2.2.6` has no wheel and its source build errors with `metadata-generation-failed`. The pins are specific to Python 3.10.12 and nothing enforces or warns about it | **FAIL** | A reader on a current Python cannot build the pinned environment at all | State the Python version as a hard prerequisite (`.python-version`, `python_requires`, or a container), and say so in the README's reproduction section | authors |
| CR-09 | Inputs are public with recorded accessions | all eight source series are GEO accessions tabulated in Table 1 and in the tracked `results/revised/stage10/table_01_cohorts.csv`; `data/raw` is gitignored and not redistributed, which is correct | **PASS** | — | — | verified here |
| CR-10 | Intermediate outputs needed for verification are preserved | all **17** committed outputs the numerical gate re-derives from are present **and tracked**, checked file by file. Large intermediates are deliberately gitignored (`de_long.csv.gz`, `gene_identity_map.csv.gz`, `leave_one_out_full.csv.gz`, hobotnica checkpoints) — none is a gate input | **PASS** | — | — | verified here |
| CR-11 | Final manuscript numbers reproduce in a clean environment | fresh venv, pandas 3.1.1 / numpy 2.5.5 / scipy 1.18.1 — all **newer** than the pins — re-derived **89 of 89** claims for the canonical manuscript and for all three variants | **PASS** | — | — | verified here |
| CR-12 | The full pipeline re-executes from raw data in a clean environment | not attempted; not feasible here. Requires R + Hobotnica + Nextflow + JDK ≥17 + ~550 MB of GEO downloads. The documented reference environment (WSL Ubuntu) **became unavailable during this audit** (`Wsl/Service/CreateInstance/HCS_E_CONNECTION_TIMEOUT`) and could not be instantiated | **NOT VERIFIED** | The strongest reproducibility claim remains unproven | Run the pipeline once end to end on a clean machine after CR-07 exists | authors |
| CR-13 | No restricted or licensed material redistributed | `.hobotnica_src` (third-party R source) is gitignored; `data/raw` and the large reference files (GTF, HGNC complete set, promoter FASTA, `go-basic.obo`) are gitignored. Only derived outputs are tracked | **PASS** | — | — | verified here |

## 3. The five levels of reproducibility, kept apart

The brief asks for these to be distinguished, and they differ materially here.

| Level | Status | What was actually done |
|---|---|---|
| 1. Unit-test success | **PASS** | 1,162 checks across 11 Python suites, 0 failures (previous session); re-confirmed for the suites touched here |
| 2. Pipeline execution | **NOT VERIFIED** | no pipeline stage was executed in this audit; no raw-data processing was re-run |
| 3. Reproduction of intermediate outputs | **NOT VERIFIED** | the 17 gate inputs were *read*, not *regenerated*. Whether re-running the pipeline reproduces them byte-for-byte is untested here |
| 4. Reproduction of final manuscript numbers | **PASS** | 89/89 re-derived from committed outputs, in an isolated venv, for all four documents |
| 5. Independent clean-environment reproduction | **NOT VERIFIED** | blocked by CR-01, CR-07, CR-08 and CR-12 |

**Passing tests is not reproducibility.** Level 4 is a strong result and it is
the level the manuscript's own §2.9 claims — "the numerical claims checked by
our validation gate are linked to the version-controlled outputs they derive
from". It is *not* evidence for levels 2, 3 or 5, and this audit does not
present it as such.

## 4. Is the NARGAB requirement achievable?

**Yes, and the remaining work is bounded.** Nothing discovered is a
dead end:

- No secret, credential or private key exists to scrub (CR-03).
- No restricted or licensed data would be redistributed (CR-13).
- The personal-data exposure is 11 already-public addresses in 10 files, and
  deleting a JSON field resolves it (CR-05).
- All result-affecting randomness is already seeded (CR-06).
- All verification inputs are already committed (CR-10).

What is genuinely outstanding is **an author decision to publish** plus two
pieces of documentation work: a dependency manifest covering the revision
(CR-07) and an explicit Python-version prerequisite (CR-08). The one item that
needs real machine time is a single clean end-to-end run (CR-12).

**This audit cannot do the release, and must not.** Publishing is an author
decision with authorship, licensing and timing implications, and no remote
exists on this repository.

## 5. Local release candidate

Staged at `results/revised/submission_readiness/release_candidate/`. It
contains **no copy of the code** — the repository is the code, and duplicating
113 files would create a second thing to keep in step. It contains the
artefacts whose *absence* is what blocks release:

| File | What it is |
|---|---|
| `PRE_RELEASE_CHECKLIST.md` | the ordered actions from this matrix, as a checklist |
| `requirements-revision.txt` | draft dependency manifest for the revision's Python stack, derived from actual imports |
| `R_DEPENDENCIES.md` | the R packages the revision's 10 R scripts load, extracted from source, with the Hobotnica provenance gap named |
| `PROPOSED_RELEASE_README.md` | replacement text for the public README's reproduction section, describing the two-phase workflow |
| `path_hardcode_fix.md` | the one-line minimal fix for CR-04 |

Nothing in that directory has been published, pushed or tagged. No remote
exists on this repository and none was created.
