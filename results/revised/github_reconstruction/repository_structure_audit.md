# Repository structure audit

## 1. Structure as found

1,331 tracked files. Top level:

```
T2D_lncRNA_Standalone/
├── README.md                     describing the FIRST-PASS analysis
├── RESULTS_SUMMARY.md            first-pass write-up
├── LICENSE                       MIT
├── requirements.txt              original pipeline deps only
├── 00_fetch_reference.py … 05_generate_figures.py    first-pass pipeline (7 files)
├── main.nf, nextflow.config, *_nextflow.sh, setup_env.sh
├── Manuscript-FINAL (2).docx     originally submitted manuscript
├── docs/            32 files — 27 of them internal stage records
├── scripts/         95 files in 13 analysis directories
├── data/            36 files (processed/, reference/, tables/, figures/)
├── results/       1,134 files — analysis outputs + stage11-15 audit records
└── tests/           15 suites (11 Python, 4 R)
```

**Diagnosis.** The *code and output* structure was already sound: `scripts/` is
organised by analysis step and `results/revised/` by analysis area. The problem was
entirely in the **public-facing documentation layer** — the README described the
superseded scope, and `docs/` was dominated by development history.

## 2. Structure as delivered

No file moved, no directory renamed. A documentation layer was added on top.

```
T2D_lncRNA_Standalone/
│
├── README.md                     ← REWRITTEN: scientific entry point
├── CITATION.cff                  ← NEW (no DOI asserted)
├── CONTRIBUTING.md               ← NEW
├── LICENSE                       unchanged (MIT)
├── requirements.txt              unchanged
├── RESULTS_SUMMARY.md            retained, labelled first-pass
│
├── docs/
│   ├── README.md                 ← NEW: separates science from internal records
│   ├── study_overview.md         ← NEW ┐
│   ├── research_questions.md     ← NEW │
│   ├── study_design.md           ← NEW │
│   ├── cohorts_and_samples.md    ← NEW │ the scientific narrative,
│   ├── analytical_workflow.md    ← NEW │ in reading order
│   ├── statistical_methods.md    ← NEW │
│   ├── results_summary.md        ← NEW │
│   ├── interpretation_and_limitations.md ← NEW │
│   ├── reproducibility.md        ← NEW │
│   ├── data_availability.md      ← NEW │
│   ├── software_environment.md   ← NEW ┘
│   ├── manuscript_revised.md     the manuscript
│   ├── journal_variants/         three journal presentations
│   └── stage*/decision_reports/review/   INTERNAL — retained, labelled
│
├── scripts/
│   ├── README.md                 ← NEW: final workflow vs first-pass
│   └── (13 analysis directories, unchanged paths)
│
├── data/
│   ├── README.md                 ← NEW
│   └── processed/ reference/ tables/ figures/   unchanged
│
├── results/
│   ├── README.md                 ← NEW: outputs vs internal records
│   └── revised/
│       ├── (analysis areas)      scientific outputs
│       └── stage11-15/, manuscript_reconstruction/,
│           submission_readiness/, github_reconstruction/   INTERNAL
│
└── tests/
    ├── README.md                 ← NEW
    └── (15 suites, unchanged)
```

## 3. Why nothing was moved

Three hard dependencies made relocation a net loss:

1. **`scripts/manuscript/validate_manuscript_numbers.py` reads 17 exact paths
   under `results/`.** Moving any of them breaks the gate that establishes the
   manuscript's numbers.
2. **The same gate reads `docs/stage7_design.md` at run time** for the
   pre-specified stability thresholds. That internal-looking file is a functional
   input; moving or "cleaning" it would break threshold verification — which is
   precisely the protection that stops a threshold being changed after seeing
   results.
3. **`tests/test_stage11.py` … `test_stage15.py` assert that earlier frozen
   outputs have not changed.** Relocating those outputs would fail the tests that
   exist to detect exactly that.

The brief's own guidance — *"Do not move scripts if doing so would break execution"*,
*"If a better structure already exists, retain it and improve its documentation"* —
points the same way. **Documentation, not migration.**

## 4. File classification

Per Part X. Full per-file detail with hashes in `file_manifest.csv` /
`file_manifest.json`.

| Category | Files | Disposition |
|---|---:|---|
| 1 — final scientific workflow | 95 | retain; `scripts/README.md` documents each directory's role |
| 1 — public scientific documentation | 19 | the new narrative + manuscript + variants |
| 2 — final scientific output | 718 | retain; `results/README.md` names the 17 gate inputs |
| 3 — supporting reproducibility | 44 | retain (tests, processed data, reference, requirements) |
| 4 — historical first-pass pipeline | 23 | **retain, labelled** — still executable, feeds the current workflow |
| 5 — internal manuscript record | 445 | **retain in place, labelled internal** |
| 6 — temporary files | 0 tracked | none tracked |
| 7 — sensitive / non-public | 0 | see `public_release_safety_audit.md` |
| 8 — unclassified | **0** | — |

### Category 4 — how the first pass is labelled

`RESULTS_SUMMARY.md`, the seven numbered scripts, `main.nf` and
`data/tables/` + `data/figures/` are retained because the reference-fetch and
cohort-parsing steps still feed the current workflow. Each location now says so:

> *"They do not on their own reproduce the reported results… If you run only
> `main.nf`, you have run the first pass, not the study."* — `scripts/README.md`
>
> *"These hold first-pass outputs… Do not read `data/tables/` as the study's
> findings."* — `data/README.md`

### Category 5 — why internal records stay

They are the audit trail; `docs/stage7_design.md` is a run-time gate input; and the
brief requires preserving the audit trail while separating it from the public
narrative. Separation is achieved by **labelling**, in `docs/README.md` and
`results/README.md`, not by deletion or relocation.

## 5. Untracked items, unchanged

| Item | Decision |
|---|---|
| `PROJECT_CLEANUP/` | pre-existing, untracked, **not touched**. Not produced by this project's build; its contents were not inventoried and no claim is made about them |
| `~$nuscript-FINAL (2).docx` | stale Word lock file from 26 Nov 2026. Inspected (162 bytes, no WINWORD process) and **left untouched**, as prior audits decided. The user may delete it |
| `venv/`, `.hobotnica_src/`, `data/raw/`, large intermediates | git-ignored; correctly excluded |

## 6. Migration decisions, summarised

| Considered | Decision | Reason |
|---|---|---|
| move `scripts/*` into the brief's suggested tree | **no** | 95 files; the existing layout is already semantically equivalent; gates and tests depend on paths |
| rename `scripts/stage7/`, `results/revised/stage7-9/` | **no** | historical names, current contents; documented instead |
| move internal `docs/stage*` to `docs/internal/` | **no** | `stage7_design.md` is a run-time gate input; other audit reports cite these paths |
| create `config/`, `environment/` directories | **no** | would be empty or near-empty; the brief forbids creating empty directories to match the diagram. Environment content went into `docs/software_environment.md` |
| delete `RESULTS_SUMMARY.md` as superseded | **no** | historical record; labelled instead |
| add a documentation layer | **yes** | the actual defect was documentation, not layout |
