# Documentation

Two distinct kinds of document live in this directory, and it matters which you
are reading.

## Scientific documentation — the study

Read in this order to understand the completed research:

| | Document | What it covers |
|---|---|---|
| 1 | [`study_overview.md`](study_overview.md) | why the question matters and what was done, in brief |
| 2 | [`research_questions.md`](research_questions.md) | the three questions the study actually addresses |
| 3 | [`study_design.md`](study_design.md) | design, scope, what the design can and cannot support |
| 4 | [`cohorts_and_samples.md`](cohorts_and_samples.md) | the eight GEO series, per-cohort, with caveats |
| 5 | [`analytical_workflow.md`](analytical_workflow.md) | each analysis step: purpose, inputs, outputs, interpretation |
| 6 | [`statistical_methods.md`](statistical_methods.md) | the statistical procedures and their stated limits |
| 7 | [`results_summary.md`](results_summary.md) | the results, with verified values and their sources |
| 8 | [`interpretation_and_limitations.md`](interpretation_and_limitations.md) | what the results mean, and the fifteen limitations |
| 9 | [`reproducibility.md`](reproducibility.md) | what can be re-run, what cannot, and the exact blockers |
| 10 | [`data_availability.md`](data_availability.md) | where the data are, what is included, what is not |
| 11 | [`software_environment.md`](software_environment.md) | languages, packages, external tools, documented gaps |

The manuscript itself is [`manuscript_revised.md`](manuscript_revised.md).
Journal-specific presentations of the same study are under
[`journal_variants/`](journal_variants/) — they differ only in framing and section
order; the Methods, Results and Limitations are identical.

## Internal development records — not the study

Everything else in this directory is an **internal record of how the analysis was
developed and revised**. These files are retained deliberately: they are the
project's audit trail, several are cited by the verification gates, and
`stage7_design.md` holds the pre-specified stability thresholds that
`scripts/manuscript/validate_manuscript_numbers.py` reads at run time.

**They are not part of the scientific narrative and should not be read as such.**
They describe design iterations, internal audits, decisions taken during revision
and correspondence about the manuscript — none of which is a finding.

Internal files in this directory:

- `stage2_de_methods_report.md`, `stage3_annotation_report.md`,
  `stage4_deconvolution_report.md`, `stage5_hobotnica_report.md`,
  `stage6_meta_analysis_report.md`, `stage7_validation_report.md`,
  `stage8_enrichment_report.md`, `stage9_motif_report.md`,
  `stage9_motif_audit.md`, `stage9_manuscript_changes.md` — per-stage development
  reports
- `stage5_execution_plan.md`, `stage6_design.md`, `stage7_design.md`,
  `stage8_design.md`, `stage10_design.md` — design documents written before each
  stage ran
- `stage_tracker.md`, `implementation_roadmap.md`, `revision_protocol.md` —
  project management
- `technical_audit.md`, `editorial_issues.md`, `scientific_gap_analysis.md`,
  `data_quality_report.md` — internal audits
- `decision_reports/` — records of specific analytical decisions
**Not published.** The internal pre-submission review and the response to
it are correspondence with a named individual. They are retained in the
working repository and are deliberately **excluded from the public
release**, so they are not listed as files here. Nothing in the
scientific account depends on reading them.

A corresponding set of internal audit records lives under `results/revised/`,
in the `stage*/`, `manuscript_reconstruction/`, `submission_readiness/` and
`github_reconstruction/` directories. The same distinction applies: those are
records of process, not results. The scientific outputs are the analysis
directories — see [`../results/README.md`](../results/README.md).
