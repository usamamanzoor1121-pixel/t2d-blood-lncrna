# Final proposed repository tree

This is the tree **as delivered**, not an aspiration. Every path below exists.
Nothing was moved or renamed; the public documentation layer was added on top of
the existing, working layout — see `repository_structure_audit.md` §3 for why.

`NEW` and `REWRITTEN` mark what this stage produced.

```
T2D_lncRNA_Standalone/
│
├── README.md                          REWRITTEN — scientific entry point
├── CITATION.cff                       NEW — no DOI asserted
├── CONTRIBUTING.md                    NEW
├── LICENSE                            MIT, unchanged
├── requirements.txt                   unchanged (first-pass deps only)
├── RESULTS_SUMMARY.md                 retained, labelled first-pass
├── .gitignore  .gitattributes         unchanged
├── Manuscript-FINAL (2).docx          originally submitted, never modified
│
├── 00_fetch_reference.py              ┐
├── 01_parse_cohorts.py                │
├── 02_meta_analysis_deg.py            │ first-pass pipeline — retained,
├── 03_report_top_hits.py              │ still executable, status labelled
├── 04_motif_analysis.py               │ in scripts/README.md
├── 04b_motif_scan_remaining.py        │
├── 05_generate_figures.py             │
├── main.nf  nextflow.config           │
├── setup_env.sh  run_nextflow.sh      │
└── install_nextflow.sh                ┘
│
├── docs/
│   ├── README.md                      NEW — splits science from internal records
│   │
│   ├── study_overview.md              NEW ┐
│   ├── research_questions.md          NEW │
│   ├── study_design.md                NEW │
│   ├── cohorts_and_samples.md         NEW │  the scientific narrative,
│   ├── analytical_workflow.md         NEW │  in reading order 1–11
│   ├── statistical_methods.md         NEW │
│   ├── results_summary.md             NEW │
│   ├── interpretation_and_limitations.md NEW │
│   ├── reproducibility.md             NEW │
│   ├── data_availability.md           NEW │
│   └── software_environment.md        NEW ┘
│   │
│   ├── manuscript_revised.md          the manuscript
│   ├── journal_variants/              three journal presentations
│   │   ├── nargab/overlay.md
│   │   ├── scientific_reports/overlay.md
│   │   └── plos_one/overlay.md
│   │
│   └── ── INTERNAL, retained and labelled ──────────────────
│       ├── stage2_de_methods_report.md … stage9_motif_report.md
│       ├── stage5_execution_plan.md, stage6/7/8/10_design.md
│       │     (stage7_design.md is a RUN-TIME INPUT to the numerical gate)
│       ├── stage_tracker.md, implementation_roadmap.md, revision_protocol.md
│       ├── technical_audit.md, editorial_issues.md,
│       │     scientific_gap_analysis.md, data_quality_report.md
│       ├── stage10_response_to_reviewer.md
│       ├── decision_reports/           4 files
│       └── review/                     the internal pre-submission review
│
├── scripts/
│   ├── README.md                      NEW — final workflow vs first pass
│   ├── setup/                 5       environment and input preparation
│   ├── annotation/            2       GENCODE biotype, identifier harmonisation
│   ├── metadata/              1       cohort and per-sample metadata
│   ├── differential_expression/ 4     R: DESeq2, limma, edgeR, Welch
│   ├── meta_analysis/        11       cross-cohort synthesis, calibration
│   ├── power_analysis/        1       power, minimum detectable effect
│   ├── deconvolution/         4       R: xCell
│   ├── hobotnica/            10       R: signature quality, nested CV, transfer
│   ├── stage7/                7       LOO stability; criterion simulation
│   ├── enrichment/           11       GO / Reactome
│   ├── motif/                11       promoter motif scan and backgrounds
│   ├── lib/                   2       shared helpers
│   └── manuscript/           26       manuscript build and the gates
│
├── data/
│   ├── README.md                      NEW
│   ├── processed/            18        per-cohort matrices + metadata
│   ├── reference/                     biotype table, motifs, promoter sequences
│   ├── tables/                        first-pass outputs, labelled
│   ├── figures/                       first-pass figures, labelled
│   └── raw/                           git-ignored, not redistributed
│
├── results/
│   ├── README.md                      NEW — outputs vs internal records
│   └── revised/
│       ├── annotation/  metadata/  differential_expression/
│       ├── meta_analysis/             ┐ scientific outputs;
│       ├── power/  deconvolution/     │ 17 files are the
│       ├── hobotnica/                 │ numerical gate's inputs
│       ├── stage7/  stage8/  stage9/  ┘ (historical names, current content)
│       ├── stage10/                   manuscript build + asset inventory
│       │
│       └── ── INTERNAL, retained and labelled ──────────────
│           ├── stage11/ … stage15/            per-stage revision records
│           ├── manuscript_reconstruction/     journal selection + 3 variants
│           ├── submission_readiness/          submission + QA audit
│           └── github_reconstruction/         THIS stage
│               ├── README_reconstruction_report.md
│               ├── repository_structure_audit.md
│               ├── scientific_evidence_map.md
│               ├── reproducibility_audit.md
│               ├── code_release_readiness.md
│               ├── public_release_safety_audit.md
│               ├── repository_manuscript_consistency.md
│               ├── github_reconstruction_summary.md
│               ├── proposed_repository_tree.md          (this file)
│               ├── file_manifest.csv / .json            1,331 files classified
│               ├── public_documentation_manifest.json   19 docs + hashes
│               ├── reconstruction_validation.json       32 checks
│               ├── repository_manuscript_consistency.json
│               └── preserved_originals/
│                   ├── README.md.original
│                   └── RESULTS_SUMMARY.md.original
│
└── tests/
    ├── README.md                      NEW
    ├── test_stage6_meta.py … test_stage15.py      11 Python suites
    ├── test_journal_variants.py
    ├── syntax_check.R
    ├── test_hobotnica_pipeline.R
    ├── test_hobotnica_reference.R
    └── test_welch_equivalence.R
```

## Not in the tree, by design

| Path | Why |
|---|---|
| `venv/` | git-ignored |
| `.hobotnica_src/` | third-party R source, git-ignored, not redistributed |
| `data/raw/` | public GEO data, not redistributed |
| large intermediates | `de_long.csv.gz`, `gene_identity_map.csv.gz`, `leave_one_out_full.csv.gz`, hobotnica checkpoints — git-ignored; **none is a gate input** |
| `config/`, `environment/` | the suggested tree's names. **Not created** — they would have been empty, and the brief forbids creating empty directories to match the diagram. Their content lives in `docs/software_environment.md` and `requirements.txt` |
| `PROJECT_CLEANUP/` | pre-existing, untracked, not touched, not inventoried |
| `~$nuscript-FINAL (2).docx` | stale Word lock file; inspected and left untouched |

## Counts

| | |
|---|---:|
| tracked files | 1,331 |
| public scientific documentation | 19 (13 new, 1 rewritten, 5 pre-existing) |
| final scientific workflow (code) | 95 |
| final scientific output | 718 |
| supporting reproducibility | 44 |
| historical first-pass, retained and labelled | 23 |
| internal records, retained and labelled | 445 |
| unclassified | **0** |
| files deleted or moved by this stage | **0** |
