#!/usr/bin/env python3
"""
build_stage10_audits.py — the three Stage 10 audit tables.

WHY THESE ARE GENERATED AND NOT HAND-WRITTEN. Each row has to point at a file
that exists, and a hand-maintained table drifts. Every figure and table row is
checked against the filesystem and hashed; every reference row is checked
against a committed Europe PMC cache record, so a citation whose metadata was
never verified cannot silently acquire the appearance of having been.

REFERENCES, specifically. Two classes are kept apart.
  * `baseline` — the authors' own references, transcribed verbatim from
    `baseline_manuscript_text.md` paragraphs 221-234. These are the authors'
    citations; Stage 10 carries them forward, renumbers them consistently
    (the baseline has two "4." and two "5." entries - reviewer critique 10)
    and does not re-verify them, because changing an author's citation is not
    Stage 10's call.
  * `stage10_verified` — references the revision itself needs. Every one was
    fetched from Europe PMC into `reference_cache/` and its author list,
    title, journal, year and pagination are read back from that cache here,
    never typed from memory. Two errors in the first manuscript draft were
    caught exactly this way: a wrong title for Szpigel et al. and a wrong
    author list for Gudmundsdottir et al.

Resource citations (GEO accessions, GENCODE, HOCOMOCO, GTEx portal, xCell)
carry an access date instead of a DOI where that is what actually identifies
the thing used. They are marked `resource`, not dressed up as journal articles.

Usage:  python3 scripts/manuscript/build_stage10_audits.py
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import re
import sys

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results/revised/stage10"
CACHE = OUT / "reference_cache"


# --------------------------------------------------------------------------
# 1. Reviewer comment mapping
# --------------------------------------------------------------------------
#: critique id, short name, issue, stage(s), outputs, exact result,
#: manuscript section, status, remaining limitation.
REVIEWER_MAP = [
    (1, "Power and strength of the null",
     "A null result without a minimum-detectable-effect analysis cannot "
     "distinguish biological from statistical absence",
     "Stage 7a",
     "results/revised/power/power_report.txt",
     "power 0.048 at d=0.3 (1.20x); 0.678 at d=0.5 (1.36x); 1.000 at d=0.8 "
     "(1.63x); MDES >200-fold at 5v5",
     "Abstract; 2.5; 3.2; 4; 4.1 item 2",
     "fully_addressed",
     "Power is approximate (normal approximation under a fixed per-gene "
     "effect), so it is design-level rather than per-gene"),
    (2, "Single DEG method and threshold",
     "A null from one method may be a property of that method",
     "Stages 2-3, 6",
     "results/revised/differential_expression/, results/revised/meta_analysis/per_method_reproducibility.csv",
     "4 methods x 6 cohorts + 2 methods x 2 cohorts; null holds under every "
     "method; 3 of 60 stable genes qualify under all four, 45 under exactly one",
     "2.2; 3.1; 3.3",
     "fully_addressed",
     "Two cohorts lack raw counts, so cross-method agreement is not measured "
     "identically across the dataset"),
    (3, "No cell-composition control",
     "Whole-blood differences may reflect cell mixture rather than regulation",
     "Stage 4",
     "docs/stage4_deconvolution_report.md",
     "adjustment removes 75-98% of within-cohort signal (coding 88.0%, "
     "non-coding 89.7%); adjusted model leaves 8 stable genes; adjustment "
     "refused for 3 of 8 cohorts",
     "Abstract; 2.6; 3.4; 4; 4.1 item 1",
     "partially_addressed",
     "Quantified, not resolved. xCell scores are enrichment scores, not "
     "fractions; no cohort has measured cell counts"),
    (4, "Limited covariate handling",
     "Unmodelled covariates confound; undocumented availability prevents "
     "assessment",
     "Stage 1",
     "results/revised/metadata/per_sample_covariates.csv",
     "per-cohort covariate availability matrix built; HbA1c, duration, "
     "treatment and complications unavailable for most cohorts",
     "2.1; Supplementary Table S1; 4.1 item 9",
     "partially_addressed",
     "Age and BMI exist for only part of the dataset, so a uniformly adjusted "
     "analysis is impossible; per-cohort exclusions not independently verified"),
    (5, "No parallel pooled comparison",
     "The cost of avoiding batch correction cannot be judged without the "
     "alternative run on the same data",
     "Stage 5",
     "results/revised/meta_analysis/pooled_combat_seq_summary.csv, results/revised/meta_analysis/pooled_vs_meta_matched.csv",
     "ComBat-seq pooled analysis run on the matched cohort and gene set and "
     "reported side by side; never combined with the primary synthesis",
     "2.4; 4.1 item 8",
     "fully_addressed",
     "Uses the matched gene set, so it quantifies pooling for this analysis "
     "rather than reproducing Tkachenko et al.'s pipeline"),
    (6, "Candidates post hoc and biotype-blind",
     "A post hoc list on unregistered thresholds, presented without biotype, "
     "overstates and mis-describes the finding",
     "Stages 6, 7, 8",
     "results/revised/stage8/table_10_candidate_disposition.csv",
     "H2AFY (rank 1) is a symbol-vintage split resolving to MACROH2A1; "
     "ENSG00000261799 (rank 2) depended on the PBMC cohort and is not "
     "evaluable in whole blood; candidate pool 68 -> 47 (-31%)",
     "2.3; 3.5; 4; 5",
     "fully_addressed",
     "Transcript-level resolution exists in one cohort only, so sub-biotype "
     "rests on gene-level annotation elsewhere"),
    (7, "Motif analysis speculative",
     "Motif occurrence is not regulation, and protein-coding support is not "
     "support for an lncRNA hypothesis",
     "Stage 9",
     "results/revised/stage9/trackA_reproduction.tsv, "
     "results/revised/stage9/motif_enrichment_results.tsv",
     "90/90 rows reproduced exactly; 58-80 of 769 motifs clear the threshold "
     "in every promoter (7.5-10.4%); 44 significant vs shuffled DNA, 0 vs 200 "
     "real promoters (0.403 vs 0.382); NR1H4 0.00 TPM and PPARA 0.71 TPM in "
     "GTEx whole blood, both last of 54 tissues; 4 factors in 1 PWM cluster",
     "Abstract; 2.8; 3.10; 4; 4.1 item 7",
     "fully_addressed",
     "Sequence-level only. Six of nine original promoter sequences were "
     "re-fetched; the serving Ensembl release is unrecoverable"),
    (8, "Wang et al. check single-cohort",
     "A negative result from one cohort is weak evidence",
     "Stages 6, 8",
     "results/revised/stage8/table_10_candidate_disposition.csv",
     "two of three panel transcripts traced to annotated loci (CHCHD2, "
     "GRINA), neither with cross-study signal; MSTRG.90147.1 is a "
     "study-specific StringTie identifier with no GENCODE equivalent",
     "3.11; 4.1 item 11",
     "fully_addressed",
     "Only one cohort has transcript-level quantification, so the panel "
     "cannot be tested at the resolution at which it was proposed"),
    (9, "No enrichment analysis",
     "Without functional analysis the paper offers no biological "
     "interpretation",
     "Stage 8",
     "docs/stage8_enrichment_report.md, "
     "results/revised/stage8/table_03_go_bp.csv",
     "specific granule lumen 5 genes, 18.1-fold, BH 4.9e-4; Reactome "
     "neutrophil degranulation 9 genes, 4.5-fold, BH 8.4e-3; rests on 9 of 60 "
     "genes; removing CAMP+MMP8 leaves 1 of 18 terms; whole-genome background "
     "would give 34 GO:BP + 16 Reactome instead of 4 + 1",
     "2.8; 3.9; 4; 4.1 item 6",
     "fully_addressed",
     "Input is the unadjusted stable set; the adjusted model leaves 8 genes, "
     "too few to analyse, so the enrichment inherits critique 3 in full"),
    (10, "Reporting gaps and editorial issues",
     "Results that cannot be inspected cannot be assessed",
     "Stages 1-9, 10",
     "results/revised/stage10/supplementary_tables.xlsx",
     "every named gap now has a committed output; two factual errors fixed: a "
     "'significantly associated with survival' claim with no survival analysis "
     "anywhere in the project, and two mutually contradictory candidate lists "
     "in Abstract vs Results",
     "Supplementary Tables S1-S6; 3.1-3.5; References",
     "fully_addressed",
     "Affiliations and author details are not modified (requires author "
     "approval). The undefined acronym 'BIRTHS' is flagged, not guessed"),
    (11, "Framing bias and biotype ambiguity",
     "A definitive null and a positive lncRNA finding were claimed together",
     "Stages 6-9",
     "results/revised/meta_analysis/criterion_variant_summary.csv, "
     "results/revised/stage7/stability_classification.csv.gz",
     "0 of 15,096 under the published criterion; 99 protein-coding + 7 lncRNA "
     "under FE synthesis with BH within stratum; 0 highly stable in any track; "
     "removing GSE221521 multiplies discoveries tenfold, Jaccard 0.068",
     "Title; Abstract; 3.2-3.3; 3.5; 4; 5",
     "fully_addressed",
     "none beyond the coverage constraint itself"),
    (12, "No positive control",
     "A null from an unvalidated pipeline is uninterpretable",
     "Stage 3",
     "results/revised/stage7/positive_control_selection.csv",
     "9/9 sex genes recovered with correct direction (XIST -8.97; Y-linked "
     "+6.5 to +8.7); neutrophil granule set 14/14, 15/15, 13/14 by method, 0 "
     "of 2,000 random sets match; TXNIP NOT recovered (1 of 7 LOO, padj 0.41)",
     "2.7; 3.7; 4.1 items 4-5",
     "partially_addressed",
     "NO lncRNA positive control exists, so the lncRNA arm has no demonstrated "
     "sensitivity floor at all. One biological control (TXNIP) failed"),
    (13, "Replication criterion unbenchmarked",
     "A bespoke criterion with unknown error behaviour supports neither a "
     "positive nor a negative conclusion",
     "Stage 6a",
     "results/revised/meta_analysis/criterion_variant_summary.csv",
     "under cohort-specific confounding: FE 58% false discoveries, Stouffer "
     "41%, concordance gate 14%; that gate cannot declare a gene below 6 "
     "cohorts and 745 of 984 evaluable lncRNAs (75.7%) are below it - a "
     "3.3-fold biotype penalty",
     "2.4; 2.7; 3.8",
     "fully_addressed",
     "Parameterised from the observed data, so it characterises this design "
     "rather than establishing general operating characteristics"),
    (14, "Small-cohort instability unquantified",
     "With group sizes spanning an order of magnitude, a cross-study result "
     "may be one cohort's result",
     "Stages 7, 7b",
     "results/revised/stage7/stability_classification.csv.gz, "
     "results/revised/hobotnica/",
     "0 highly stable in any track; 60 distinct protein-coding moderately "
     "stable (82 gene-method rows), 1 lncRNA (BAIAP2-DT); chance H is "
     "~0.501 not 0; 5 of 28 survive the selection-aware null; nested CV over "
     "240 folds in the 3 eligible cohorts gives mean held-out separation "
     "+0.026, +0.056 in GSE114192, 85/240 folds BH-significant, 4 cohorts "
     "ineligible at min group sizes 8/5/10/25; 624 transfers mean separation "
     "-0.0015, 50.8% above null (p=0.72); in-sample separation predicted by "
     "cohort size (rho=-0.929, p=0.0067)",
     "Abstract; 2.8; 3.3; 3.6; 4",
     "fully_addressed",
     "With seven cohorts, leave-one-out has limited resolution: a gene can be "
     "moderately stable and still depend on a particular pair of cohorts"),
    (15, "Conclusion overreach and biotype-blind language",
     "The conclusion claimed a stronger null than power allows and a stronger "
     "candidate claim than biotype composition allows",
     "Stages 6-9, 10",
     "results/revised/stage10/stage10_claim_audit.tsv",
     "42 claims audited: 15 contradicted, 15 supported, 9 partially "
     "supported, 3 unresolved; the submitted draft had inverted an earlier "
     "draft's hedge from 'are not put forward as validated biomarkers' to "
     "'should be considered as putative biomarkers'",
     "Title; Abstract; 4; 5",
     "fully_addressed",
     "none"),
]

_MAP_COLS = ["critique_id", "critique", "scientific_issue", "stage",
             "key_outputs", "exact_result", "manuscript_section", "status",
             "remaining_limitation"]


# --------------------------------------------------------------------------
# 1b. Table 1 — cohort-level summary
# --------------------------------------------------------------------------
#: Group sizes are recomputed from the per-sample covariate table, except
#: GSE280402, whose GEO sample titles cannot be joined to its count-matrix
#: columns (see results/revised/metadata/covariate_availability.csv); its
#: 8/8 split is read from the Stage 6 report, which derived it from the
#: matrix column order. n_methods and role likewise come from Stage 6.
_COHORT_META = {
    "GSE181143": (4, "primary", ""),
    "GSE221521": (4, "primary", ""),
    "GSE114192": (4, "primary", ""),
    "GSE184050": (2, "primary", "GEO tissue field reads 'peripheral blood'; "
                                "whole-blood status not established"),
    "GSE153315": (4, "primary", ""),
    "GSE280402": (4, "primary", "sample titles not joinable to count-matrix "
                                "columns; no covariates attachable"),
    "GSE154881": (4, "primary", ""),
    "GSE185011": (2, "PBMC - sensitivity only, never pooled",
                  "peripheral blood mononuclear cells, not whole blood"),
}
#: cohort -> (n T2D, n Control) where the per-sample table cannot supply them.
_FROM_STAGE6 = {"GSE280402": (8, 8)}


def build_cohort_table() -> pd.DataFrame:
    src = ROOT / "results/revised/metadata/per_sample_covariates.csv"
    d = pd.read_csv(src)
    counts = d.pivot_table(index="cohort", columns="diagnosis",
                           values="sample_id", aggfunc="count").fillna(0)
    tissue = d.groupby("cohort")["tissue"].agg(
        lambda x: "; ".join(sorted(set(map(str, x)))))
    rows = []
    for cohort, (n_methods, role, note) in _COHORT_META.items():
        if cohort in _FROM_STAGE6:
            t2d, ctrl = _FROM_STAGE6[cohort]
            tis, origin = "whole blood", "Stage 6 report"
        else:
            t2d = int(counts.loc[cohort, "T2D"])
            ctrl = int(counts.loc[cohort, "Control"])
            tis, origin = tissue[cohort], "per_sample_covariates.csv"
        rows.append({"cohort": cohort, "tissue_as_reported": tis,
                     "n_T2D": t2d, "n_Control": ctrl, "n_total": t2d + ctrl,
                     "n_de_methods": n_methods, "role": role,
                     "note": note, "group_sizes_from": origin})
    out = pd.DataFrame(rows)
    wb = out[out["role"].str.startswith("primary")]
    assert wb["n_T2D"].sum() == 239, wb["n_T2D"].sum()
    assert wb["n_Control"].sum() == 217, wb["n_Control"].sum()
    assert wb["n_total"].sum() == 456, wb["n_total"].sum()
    return out


# --------------------------------------------------------------------------
# 2. Figures and tables
# --------------------------------------------------------------------------
#: label, kind, title, source path relative to repo root, placement, section.
#: Placement is a proposal: these are committed analysis figures, and which
#: become main-text figures is an editorial decision the authors may change.
ASSETS = [
    ("Figure 1", "figure", "Gene and lncRNA coverage across whole-blood cohorts, by biotype",
     "results/revised/meta_analysis/figures/Fig_S6a_coverage_by_biotype.png",
     "main", "3.1, 3.5"),
    ("Figure 2", "figure", "Published criterion: no significant gene in any of four variants",
     "results/revised/meta_analysis/figures/Fig_S6e_criterion_variants.png",
     "main", "3.2"),
        # Stage 15: re-mapped. The previous Figure 3 and Figure 5 titles described
    # a power figure and a cell-composition figure; both mapped files are in
    # fact replication-criterion simulation figures, and the project contains
    # no power or cell-composition figure at all.
    ("Figure 3", "figure", "Leave-one-cohort-out stability of the discovery list",
     "results/revised/stage7/figures/Fig_S7f_leave_one_out_stability.png",
     "main", "3.3"),
    ("Figure 4", "figure", "Simulated sensitivity by true effect size, and false positives under the complete null",
     "results/revised/stage7/figures/Fig_S7a_sensitivity_and_null.png",
     "main", "3.8"),
    ("Figure 5", "figure", "False-discovery rate and the sensitivity trade-off under cohort-specific confounding",
     "results/revised/stage7/figures/Fig_S7b_confounding_tradeoff.png",
     "main", "3.8"),
    ("Figure 6", "figure", "Enrichment of the stability-filtered set against the eligible-gene background",
     "results/revised/stage8/figures/Fig_S8a_primary_enrichment_dotplot.png",
     "main", "3.9"),
    ("Figure 7", "figure", "Motif significance inverts by background: shuffled DNA versus real promoters",
     "results/revised/stage9/figures/Fig_S9f_significance_by_background.png",
     "main", "3.10"),

    ("Figure S1", "figure", "P-value distributions per cohort and method",
     "results/revised/meta_analysis/figures/Fig_S6b_pvalue_distributions.png",
     "supplementary", "3.2"),
    ("Figure S2", "figure", "Forest plots for the highest-ranked genes",
     "results/revised/meta_analysis/figures/Fig_S6c_forest_plots.png",
     "supplementary", "3.3"),
    ("Figure S3", "figure", "Directional concordance against the exact binomial expectation",
     "results/revised/meta_analysis/figures/Fig_S6d_directional_concordance.png",
     "supplementary", "3.8"),
    ("Figure S4", "figure", "Pooled ComBat-seq analysis versus the primary synthesis",
     "results/revised/meta_analysis/figures/Fig_S6f_pooled_vs_meta.png",
     "supplementary", "2.4"),
    ("Figure S5", "figure", "Original candidate list before and after identifier harmonisation",
     "results/revised/meta_analysis/figures/Fig_S6g_candidate_comparison.png",
     "supplementary", "3.5"),
    ("Figure S6", "figure", "Coverage and biotype composition of the evaluable gene set",
     "results/revised/stage7/figures/Fig_S7c_coverage_and_biotype.png",
     "supplementary", "3.5"),
    ("Figure S7", "figure", "Technical positive control: sex-differential genes",
     "results/revised/stage7/figures/Fig_S7d_positive_control_sex.png",
     "supplementary", "3.7"),
    ("Figure S8", "figure", "Biological positive control: neutrophil granule gene set",
     "results/revised/stage7/figures/Fig_S7e_positive_control_neutrophil.png",
     "supplementary", "3.7"),
    ("Figure S9", "figure", "Stability of the original candidates",
     "results/revised/stage7/figures/Fig_S7g_candidate_stability.png",
     "supplementary", "3.5"),
    ("Figure S10", "figure", "Signature structure against matched and selection-aware nulls",
     "results/revised/hobotnica/figures/Fig_S5a_global_structure_vs_baseline.png",
     "supplementary", "3.6"),
    ("Figure S11", "figure", "In-sample H-scores against matched random gene-set nulls",
     "results/revised/hobotnica/figures/Fig_S5b_in_sample_hscores.png",
     "supplementary", "3.6"),
    ("Figure S12", "figure", "Cross-cohort signature transfer",
     "results/revised/hobotnica/figures/Fig_S5c_cross_cohort_transfer.png",
     "supplementary", "3.6"),
    ("Figure S13", "figure", "Nested cross-validation on held-out samples",
     "results/revised/hobotnica/figures/Fig_S5d_nested_cv_heldout.png",
     "supplementary", "3.6"),
    ("Figure S14", "figure", "Biotype composition of the assessed signatures",
     "results/revised/hobotnica/figures/Fig_S5e_signature_biotype_composition.png",
     "supplementary", "3.6"),
    ("Figure S15", "figure", "Enrichment p-value calibration",
     "results/revised/stage8/figures/Fig_S8b_pvalue_calibration.png",
     "supplementary", "3.9"),
    ("Figure S16", "figure", "Background choice and apparent enrichment",
     "results/revised/stage8/figures/Fig_S8c_background_sensitivity.png",
     "supplementary", "3.9"),
    ("Figure S17", "figure", "Granule gene concept membership",
     "results/revised/stage8/figures/Fig_S8d_granule_gene_concept.png",
     "supplementary", "3.9"),
    ("Figure S18", "figure", "Enriched-term redundancy clustering",
     "results/revised/stage8/figures/Fig_S8e_term_redundancy.png",
     "supplementary", "3.9"),
    ("Figure S19", "figure", "Descriptive annotation of the lncRNA candidates",
     "results/revised/stage8/figures/Fig_S8f_lncrna_candidate_annotation.png",
     "supplementary", "3.5"),
    ("Figure S20", "figure", "Motif-match saturation across promoters",
     "results/revised/stage9/figures/Fig_S9a_motif_saturation.png",
     "supplementary", "3.10"),
    ("Figure S21", "figure", "Observed versus background motif hit fractions",
     "results/revised/stage9/figures/Fig_S9b_observed_vs_background.png",
     "supplementary", "3.10"),
    ("Figure S22", "figure", "PWM threshold sensitivity",
     "results/revised/stage9/figures/Fig_S9c_threshold_sensitivity.png",
     "supplementary", "3.10"),
    ("Figure S23", "figure", "Whole-blood expression of the implicated transcription factors",
     "results/revised/stage9/figures/Fig_S9d_tf_blood_expression.png",
     "supplementary", "3.10"),
    ("Figure S24", "figure", "PWM similarity clustering of the implicated motifs",
     "results/revised/stage9/figures/Fig_S9e_motif_redundancy.png",
     "supplementary", "3.10"),

    ("Table 1", "table", "Cohorts, tissue, group sizes, method eligibility and role",
     "results/revised/stage10/table_01_cohorts.csv",
     "main", "2.1, 3.1"),
    ("Table 2", "table", "Published criterion: four variants, genes significant in each",
     "results/revised/meta_analysis/criterion_variant_summary.csv",
     "main", "3.2"),
    ("Table 3", "table", "Stability classification of the fixed-effect discovery list",
     "results/revised/stage7/stability_classification.csv.gz",
     "main", "3.3"),
    ("Table 6", "table", "Significantly enriched terms against the eligible-gene background",
     "results/revised/stage8/table_03_go_bp.csv",
     "main", "3.9"),
    ("Table 7", "table", "Motif enrichment against shuffled DNA and against real promoters",
     "results/revised/stage9/motif_enrichment_results.tsv",
     "main", "3.10"),
    ("Table 4", "table", "Disposition of every candidate reported in the original analysis",
     "results/revised/stage8/table_10_candidate_disposition.csv",
     "main", "3.5"),
    # Added in Stage 14 to satisfy the structural requirement that a reader be
    # able to compare the four validation devices without reconstructing their
    # differences from prose. It summarises method and limitation rather than
    # data, so it is defined inline in the manuscript and has no separate data
    # file; the manuscript is named as its source so it is still hashed.
    ("Table 5", "table", "The four signature-validation devices compared: data used, whether gene selection is repeated, whether evaluation is held out, main result and main limitation",
     "docs/manuscript_revised.md",
     "main", "3.6"),

    ("Table S1", "table", "Per-cohort covariate availability and adjustability",
     "results/revised/metadata/covariate_availability.csv",
     "supplementary", "2.1"),
    ("Table S1b", "table", "Per-sample covariates as extracted from GEO",
     "results/revised/metadata/per_sample_covariates.csv",
     "supplementary", "2.1"),
    ("Table S2", "table", "Gene coverage by biotype and cohort count",
     "results/revised/meta_analysis/gene_cohort_coverage.csv.gz",
     "supplementary", "3.5"),
    ("Table S3", "table", "Background universe definitions used for enrichment",
     "results/revised/stage8/table_02_background_universe.csv",
     "supplementary", "2.8"),
    ("Table S4", "table", "Enrichment sensitivity across gene sets and backgrounds",
     "results/revised/stage8/table_08_sensitivity_comparison.csv",
     "supplementary", "3.9"),
    ("Table S5", "table", "Exact reproduction of the original motif scan",
     "results/revised/stage9/trackA_reproduction.tsv",
     "supplementary", "3.10"),
    ("Table S6", "table", "Transcription-factor expression and literature verdicts",
     "results/revised/stage9/tf_evidence_verdict.tsv",
     "supplementary", "3.10"),
    ("Table S7", "table", "Positive-control gene sets and recovery",
     "results/revised/stage7/positive_control_selection.csv",
     "supplementary", "3.7"),
    ("Table S8", "table", "External evidence with retrieval provenance and access dates",
     "results/revised/stage8/external_evidence_rollup.csv",
     "supplementary", "3.9"),
    ("Table S9", "table", "Pooled ComBat-seq analysis versus the primary synthesis",
     "results/revised/meta_analysis/pooled_vs_meta_matched.csv",
     "supplementary", "2.4"),
]

_ASSET_COLS = ["label", "kind", "title", "source_file", "placement",
               "manuscript_section", "exists", "bytes", "md5",
               "generating_stage"]

#: directory prefix -> stage that produced it.
_STAGE_OF = {
    "results/revised/metadata": "Stage 1",
    "results/revised/hobotnica": "Stage 3/7b",
    "results/revised/pooled": "Stage 5",
    "results/revised/meta_analysis": "Stage 6",
    "results/revised/power": "Stage 7a",
    "results/revised/stage7": "Stage 7",
    "results/revised/stage8": "Stage 8",
    "results/revised/stage9": "Stage 9",
    "results/revised/stage10": "Stage 10",
    # An inline summary table defined in the manuscript itself rather
    # than generated from a data file (Table 5, added in Stage 14).
    "docs/manuscript_revised.md": "Stage 14 (inline)",
}


def _stage_of(rel: str) -> str:
    for prefix, stage in _STAGE_OF.items():
        if rel.startswith(prefix):
            return stage
    return "unknown"


def build_assets() -> pd.DataFrame:
    rows = []
    for label, kind, title, rel, placement, section in ASSETS:
        p = ROOT / rel
        exists = p.is_file()
        md5 = ""
        size = 0
        if exists:
            size = p.stat().st_size
            md5 = hashlib.md5(p.read_bytes()).hexdigest()
        rows.append({
            "label": label, "kind": kind, "title": title, "source_file": rel,
            "placement": placement, "manuscript_section": section,
            "exists": "yes" if exists else "NO",
            "bytes": size, "md5": md5, "generating_stage": _stage_of(rel),
        })
    return pd.DataFrame(rows, columns=_ASSET_COLS)


# --------------------------------------------------------------------------
# 3. References
# --------------------------------------------------------------------------
#: The authors' own references, verbatim from the extracted baseline. Order
#: follows the baseline's EndNote numbering 1-14; the two bare GEO accession
#: entries (which the baseline also numbers "4." and "5.", hence the
#: inconsistent numbering the reviewer noted) are appended as resources.
BASELINE_REFS = [
    "Tkachenko AA, Tonyan ZN, Nasykhova YA, Barbitoff YA, Renev IN, Danilova "
    "MM, et al. Cross-Study Meta-Analysis of blood transcriptomes in type 2 "
    "diabetes. International Journal of Molecular Sciences. 2025;26(24):12046.",
    "Wang Y, Qu Y, Dong M, Zhang Y, Zhao N, Song S, et al. Integrated "
    "transcriptome and single-cell sequencing analysis identify blood-pancreas "
    "shared lncRNA biomarkers in new-onset T2DM. PLoS One. 2026;21(3):e0345359.",
    "Clough E, Barrett T, Wilhite SE, Ledoux P, Evangelista C, Kim IF, et al. "
    "NCBI GEO: archive for gene expression and epigenomics data sets: 23-year "
    "update. Nucleic Acids Research. 2024;52(D1):D138-D144.",
    "Xiang Z-Y, Chen S-L, Qin X-R, Lin S-L, Xu Y, Lu L-N, et al. Changes and "
    "related factors of blood CCN1 levels in diabetic patients. Frontiers in "
    "Endocrinology. 2023;14:1131993.",
    "Zhu H, Chen Y-m, Gong W-k, Lai J-b, Yao B-b, Zhao Z-j, et al. Shared and "
    "specific biological signalling pathways for diabetic retinopathy, "
    "peripheral neuropathy and nephropathy by high-throughput sequencing "
    "analysis. Diabetes and Vascular Disease Research. 2022;19(4):14791641221122918.",
    "Chen H-H, Petty LE, North KE, McCormick JB, Fisher-Hoch SP, Gamazon ER, "
    "et al. Novel diabetes gene discovery through comprehensive "
    "characterization and integrative analysis of longitudinal gene expression "
    "changes. Human Molecular Genetics. 2022;31(18):3191-3205.",
    "Queiroz AT, Vinhaes CL, Fukutani ER, Gupte AN, Kumar NP, Fukutani KF, et "
    "al. A multi-center, prospective cohort study of whole blood gene "
    "expression in the tuberculosis-diabetes interaction. Scientific Reports. "
    "2023;13(1):7769.",
    "Eckold C, Kumar V, Weiner J, Alisjahbana B, Riza A-L, Ronacher K, et al. "
    "Impact of intermediate hyperglycemia and diabetes on immune dysfunction "
    "in tuberculosis. Clinical Infectious Diseases. 2021;72(1):69-78.",
    # AD-10, authorised 2026-11-14: the authors elected to keep this entry,
    # cite it beside DESeq2, and upgrade it to the canonical record. The
    # submitted manuscript listed the Nature Precedings preprint with no
    # volume, pages or DOI; Europe PMC indexes the published version, cached
    # at results/revised/stage12/reference_cache/europepmc_anders_huber_2010.json.
    "Anders S, Huber W. Differential expression analysis for sequence count "
    "data. Genome Biology. 2010;11(10):R106. doi:10.1186/gb-2010-11-10-r106.",
    "Welch BL. The generalization of 'Student's' problem when several "
    "different population variances are involved. Biometrika. 1947;34(1-2):28-35.",
    "Benjamini Y, Hochberg Y. Controlling the false discovery rate: a "
    "practical and powerful approach to multiple testing. Journal of the Royal "
    "Statistical Society: Series B (Methodological). 1995;57(1):289-300.",
    "Frankish A, Carbonell-Sala S, Diekhans M, Jungreis I, Loveland JE, Mudge "
    "JM, et al. GENCODE: reference annotation for the human and mouse genomes "
    "in 2023. Nucleic Acids Research. 2023;51(D1):D942-D949.",
    "Yates A, Beal K, Keenan S, McLaren W, Pignatelli M, Ritchie GR, et al. "
    "The Ensembl REST API: Ensembl data for any language. Bioinformatics. "
    "2015;31(1):143-145.",
    "Kulakovskiy IV, Vorontsov IE, Yevshin IS, Sharipov RN, Fedorova AD, "
    "Rumynskiy EI, et al. HOCOMOCO: towards a complete collection of "
    "transcription factor binding models for human and mouse via large-scale "
    "ChIP-Seq analysis. Nucleic Acids Research. 2018;46(D1):D252-D259.",
]

#: Cached Europe PMC records -> references the revision itself needs, with
#: what each supports. Journal title, year, volume, issue, pages, authors and
#: title all come from the cache, never from this file.
VERIFIED_REFS = [
    ("gudmundsdottir", "external evidence for the neutrophil-granule positive "
                       "control (Stage 3) and the granule enrichment (Stage 8)"),
    ("szpigel", "source evidence for the TXNIP positive control (Stage 3)"),
    ("gtex_2020", "whole-blood expression of the motif-implicated "
                  "transcription factors (Stage 9)"),
    ("deseq2", "one of the four differential-expression methods (Stage 2)"),
    ("edger", "one of the four differential-expression methods (Stage 2)"),
    ("limma", "one of the four differential-expression methods (Stage 2)"),
    ("xcell", "deconvolution method actually used, in place of CIBERSORTx "
              "(Stage 4)"),
    ("combatseq", "pooled comparison analysis (Stage 5)"),
    ("hobotnica", "signature-quality assessment (Stage 3/7b)"),
    ("go_ashburner", "Gene Ontology, enrichment analysis (Stage 8)"),
    ("goa", "GO annotation source, GAF 2.2 (Stage 8)"),
    ("kegg", "KEGG pathways, enrichment analysis (Stage 8)"),
    ("reactome", "Reactome pathways, enrichment analysis (Stage 8)"),
    ("hgnc", "authoritative identifier bridging and symbol harmonisation "
             "(Stage 6)"),
    ("altschul_erikson", "dinucleotide-preserving shuffle null for the motif "
                         "re-analysis (Stage 9)"),
]

#: Resource citations: an access date, not a DOI, is what identifies these.
RESOURCE_REFS = [
    ("NCBI Gene Expression Omnibus. GSE154881. "
     "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154881 "
     "(no associated peer-reviewed publication identified in the GEO record; "
     "cited by accession. Accessed September 2026.)",
     "cohort data source; carried forward verbatim from the baseline"),
    ("NCBI Gene Expression Omnibus. GSE153315. "
     "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153315 "
     "(no associated peer-reviewed publication identified in the GEO record; "
     "cited by accession. Accessed September 2026.)",
     "cohort data source; carried forward verbatim from the baseline"),
    ("GTEx Portal, GTEx Analysis V8 (datasetId gtex_v8), median gene-level TPM "
     "by tissue. https://gtexportal.org/ (accessed November 2026; retrieval "
     "manifest: results/revised/stage9/tf_evidence_fetch_manifest.csv)",
     "the actual queried resource behind the Stage 9 expression figures"),
]


def _fmt_verified(key: str) -> dict:
    path = CACHE / f"europepmc_{key}.json"
    if not path.is_file():
        return {"citation": "", "pmid": "", "doi": "",
                "verified": "NO - cache record missing", "accessed": ""}
    d = json.loads(path.read_text(encoding="utf-8"))
    res = d.get("resultList", {}).get("result", [])
    if not res:
        return {"citation": "", "pmid": "", "doi": "",
                "verified": "NO - no hit in cached response", "accessed": ""}
    r = res[0]
    ji = r.get("journalInfo", {}) or {}
    journal = (ji.get("journal") or {}).get("title") or ""
    # Journal names arrive lower-cased from Europe PMC for some records.
    journal = journal.title() if journal.islower() else journal
    title = re.sub(r"\s+", " ", r.get("title", "")).rstrip(".")
    # Strip the italic markup Europe PMC embeds in some titles.
    for tag in ("<i>", "</i>", "<sub>", "</sub>"):
        title = title.replace(tag, "")
    authors = (r.get("authorString") or "").rstrip(".")
    vol = ji.get("volume") or ""
    issue = f"({ji.get('issue')})" if ji.get("issue") else ""
    pages = r.get("pageInfo") or ""
    year = ji.get("yearOfPublication") or r.get("pubYear") or ""
    cite = f"{authors}. {title}. {journal}. {year};{vol}{issue}"
    if pages:
        cite += f":{pages}"
    cite += "."
    if r.get("doi"):
        cite += f" doi:{r['doi']}."
    return {"citation": cite, "pmid": r.get("pmid", ""),
            "doi": r.get("doi", ""), "verified": "yes",
            "accessed": d.get("_access_datetime_utc", "")}


def build_references() -> tuple[pd.DataFrame, list[str]]:
    rows, listing, n = [], [], 0
    for cite in BASELINE_REFS:
        n += 1
        rows.append({
            "ref_number": n, "citation": cite, "origin": "baseline",
            "verification": "transcribed verbatim from the baseline "
                            "manuscript (the authors' own citation); not "
                            "re-verified by Stage 10",
            "pmid": "", "doi": "", "verified": "author-supplied",
            "accessed_utc": "",
            "supports": "carried forward from the submitted manuscript",
        })
        listing.append(f"{n}. {cite}")
    for key, supports in VERIFIED_REFS:
        n += 1
        f = _fmt_verified(key)
        rows.append({
            "ref_number": n, "citation": f["citation"],
            "origin": "stage10_verified",
            "verification": f"Europe PMC record cached at "
                            f"results/revised/stage10/reference_cache/"
                            f"europepmc_{key}.json; author list, title, "
                            f"journal, year and pagination read from it",
            "pmid": f["pmid"], "doi": f["doi"], "verified": f["verified"],
            "accessed_utc": f["accessed"], "supports": supports,
        })
        listing.append(f"{n}. {f['citation']}")
    for cite, supports in RESOURCE_REFS:
        n += 1
        rows.append({
            "ref_number": n, "citation": cite, "origin": "resource",
            "verification": "resource citation with access date; identified "
                            "by accession or portal version, not by DOI",
            "pmid": "", "doi": "", "verified": "resource",
            "accessed_utc": "", "supports": supports,
        })
        listing.append(f"{n}. {cite}")
    return pd.DataFrame(rows), listing


# --------------------------------------------------------------------------
def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    ct = build_cohort_table()
    ct.to_csv(OUT / "table_01_cohorts.csv", index=False)
    print(f"cohort table     : {len(ct)} cohorts; whole-blood primary "
          f"{ct[ct['role'].str.startswith('primary')]['n_total'].sum()} samples "
          f"(239 T2D / 217 Control) - group-size assertions passed")

    m = pd.DataFrame(REVIEWER_MAP, columns=_MAP_COLS)
    assert len(m) == 15, f"expected 15 critiques, got {len(m)}"
    m.to_csv(OUT / "stage10_reviewer_comment_mapping.tsv", sep="\t",
             index=False)

    a = build_assets()
    a.to_csv(OUT / "stage10_figure_table_audit.tsv", sep="\t", index=False)

    r, listing = build_references()
    r.to_csv(OUT / "stage10_reference_audit.tsv", sep="\t", index=False)
    (OUT / "reference_list.md").write_text(
        "# Revised reference list\n\n"
        "Generated by `scripts/manuscript/build_stage10_audits.py`. "
        "Verification status per entry is in `stage10_reference_audit.tsv`.\n\n"
        + "\n\n".join(listing) + "\n", encoding="utf-8")

    missing = a.loc[a["exists"] == "NO", "source_file"].tolist()
    unverified = r.loc[r["verified"].str.startswith("NO"), "ref_number"].tolist()

    print(f"reviewer mapping : {len(m)} critiques "
          f"({(m['status'] == 'fully_addressed').sum()} fully, "
          f"{(m['status'] == 'partially_addressed').sum()} partially)")
    print(f"figures / tables : {len(a)} assets "
          f"({(a['kind'] == 'figure').sum()} figures, "
          f"{(a['kind'] == 'table').sum()} tables; "
          f"{(a['placement'] == 'main').sum()} main-text)")
    print(f"references       : {len(r)} "
          f"({(r['origin'] == 'baseline').sum()} baseline, "
          f"{(r['origin'] == 'stage10_verified').sum()} verified, "
          f"{(r['origin'] == 'resource').sum()} resource)")
    if missing:
        print(f"\nMISSING SOURCE FILES ({len(missing)}):")
        for x in missing:
            print(f"  {x}")
    if unverified:
        print(f"\nUNVERIFIED REFERENCES: {unverified}")
    print(f"\nwrote -> {OUT}")
    if missing or unverified:
        sys.exit(1)


if __name__ == "__main__":
    main()
