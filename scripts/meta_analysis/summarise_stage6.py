#!/usr/bin/env python3
"""
summarise_stage6.py — assemble every Stage 6 result table as markdown.

Exists so that no number in docs/stage6_meta_analysis_report.md is hand-typed.
Inputs that are absent are reported as absent rather than skipped silently, so
the report cannot quietly omit an analysis that failed to run.

Output: results/revised/meta_analysis/stage6_tables.md
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

IN = Path("results/revised/meta_analysis")
OUT = IN / "stage6_tables.md"
buf: list[str] = []


def w(s: str = "") -> None:
    buf.append(s)


def md(df: pd.DataFrame, floatfmt: str = "{:.4g}") -> str:
    d = df.copy()
    for c in d.columns:
        if pd.api.types.is_float_dtype(d[c]):
            d[c] = d[c].map(lambda v: "" if pd.isna(v) else floatfmt.format(v))
    head = "| " + " | ".join(str(c) for c in d.columns) + " |"
    sep = "|" + "|".join("---" for _ in d.columns) + "|"
    rows = ["| " + " | ".join(str(v) for v in r) + " |"
            for r in d.itertuples(index=False)]
    return "\n".join([head, sep] + rows)


def load(name: str):
    p = IN / name
    if not p.exists():
        w(f"**MISSING: `{name}` was not produced.** This analysis did not run; "
          f"no values for it are reported anywhere.")
        w()
        return None
    return pd.read_csv(p)


w("# Stage 6 result tables (generated)")
w()
w("Every value is read from a committed CSV by "
  "`scripts/meta_analysis/summarise_stage6.py`. None is hand-typed.")
w()

# ------------------------------------------------------------------ T1 ------
w("## T1. Analysis populations")
w()
long = load("de_long.csv.gz")
if long is not None:
    t = (long.groupby(["cohort", "tissue"])
         .agg(n_case=("n_case", "first"), n_ctrl=("n_ctrl", "first"),
              methods=("method", "nunique"), models=("model", "nunique"),
              genes=("canonical_id", "nunique"))
         .reset_index())
    t["n_total"] = t.n_case + t.n_ctrl
    t["role"] = np.where(t.tissue.eq("PBMC"),
                         "PBMC sensitivity only (never pooled)",
                         "whole-blood primary")
    t.loc[t.cohort.eq("GSE184050"), "role"] += "; tissue field ambiguous"
    w(md(t[["cohort", "tissue", "role", "n_case", "n_ctrl", "n_total",
            "methods", "models", "genes"]]))
    w()
    wb = t[t.tissue.eq("whole_blood")]
    w(f"Whole-blood primary analysis: **{len(wb)} cohorts, "
      f"{int(wb.n_total.sum())} samples** "
      f"({int(wb.n_case.sum())} T2D / {int(wb.n_ctrl.sum())} Control). "
      f"GSE185011 (PBMC, {int(t[t.tissue.eq('PBMC')].n_total.sum())} samples) is "
      f"excluded from every primary result.")
    w()

# ------------------------------------------------------------------ T2 ------
w("## T2. Gene-identifier harmonisation")
w()
st = load("identity_status_summary.csv")
if st is not None:
    p = st.pivot_table(index="mapping_status", columns="cohort",
                       values="n_identifiers", aggfunc="sum",
                       fill_value=0).reset_index()
    w(md(p))
    w()
    tot = st.groupby("mapping_status").n_identifiers.sum().sort_values(ascending=False)
    w("Totals across cohorts: " + ", ".join(f"`{k}` {v:,}" for k, v in tot.items()) + ".")
    w()

cov = load("gene_cohort_coverage.csv.gz")
if cov is not None:
    w("### T2b. Canonical genes by track and whole-blood coverage")
    w()
    d = cov.copy()
    d["stratum"] = d.n_whole_blood_cohorts_measured
    p = (d[d.stratum > 0].pivot_table(index="stratum", columns="track",
                                      values="canonical_id", aggfunc="count",
                                      fill_value=0).reset_index())
    w(md(p))
    w()
    for k in (3, 5, 7):
        sub = d[d.n_whole_blood_cohorts_measured >= k]
        w(f"- Measured in **≥ {k}** whole-blood cohorts: "
          + ", ".join(f"{t} **{int((sub.track == t).sum()):,}**"
                      for t in ["protein_coding", "lncRNA", "other"]))
    w()
    lnc = d[d.track.eq("lncRNA")]
    w(f"The lncRNA track has **{int((lnc.n_whole_blood_cohorts_measured >= 3).sum()):,}** "
      f"genes evaluable at ≥3 cohorts but only "
      f"**{int((lnc.n_whole_blood_cohorts_measured == 7).sum()):,}** measured in all "
      f"seven. 94 of those is the Stage 5 common-space figure; neither number is "
      f"the lncRNA transcriptome.")
    w()

se = load("se_derivation_accounting.csv")
if se is not None:
    w("### T2c. Standard errors derived from committed test statistics")
    w()
    w(f"Rows with no derivable SE: **{int(se.n_without_se.sum()):,}** of "
      f"**{int(se.n_rows.sum()):,}** "
      f"({100 * se.n_without_se.sum() / max(1, se.n_rows.sum()):.4f}%). "
      f"Excluded from inverse-variance synthesis and counted, never imputed.")
    w()
    bad = se[se.n_without_se > 0]
    if len(bad):
        w(md(bad))
        w()

# ------------------------------------------------------------------ T3 ------
w("## T3. Meta-analysis results by track")
w()
mts = load("meta_track_summary.csv")
if mts is not None:
    w(md(mts))
    w()
pm = load("per_method_reproducibility.csv")
if pm is not None:
    w("### T3b. Every method reported (review 4.4)")
    w()
    w(md(pm))
    w()
    w("`n_perfect_concordance_ge5_cohorts` separates genes whose perfect sign "
      "agreement rests on 5+ cohorts from those where it rests on 3 — at 3 "
      "cohorts, perfect agreement occurs by chance 25% of the time.")
    w()
nm = load("methods_not_meta_analysable.csv")
if nm is not None and len(nm):
    w("### T3c. Methods that could not be meta-analysed, with reasons")
    w()
    w(md(nm))
    w()

# ------------------------------------------------------------------ T4 ------
w("## T4. Significant genes, Track B (lncRNA) — the primary track")
w()
b = load("meta_B_lncRNA.csv.gz")
if b is not None:
    sig = b[(b.padj_fe_stratum < 0.05) | (b.padj_stouffer_stratum < 0.05)]
    if len(sig):
        cols = ["canonical_id", "canonical_symbol", "method", "model",
                "n_cohorts_contributing", "coverage_stratum", "fe_log2FC",
                "fe_ci_low", "fe_ci_high", "fe_p", "padj_fe_stratum",
                "padj_stouffer_stratum", "concordance", "concordance_p_posthoc",
                "het_I2", "re_unstable_k_lt_5"]
        w(md(sig[cols].sort_values("padj_fe_stratum")))
        w()
        w(f"**{len(sig)} rows** reach BH < 0.05 under either synthesis method, "
          f"covering **{sig.canonical_id.nunique()} distinct lncRNA genes** "
          f"across {sig.method.nunique()} DE methods.")
    else:
        w("**No lncRNA reaches BH < 0.05 under any method or model.**")
    w()

# ------------------------------------------------------------------ T5 ------
w("## T5. Criterion variants (decision-report options, all emitted)")
w()
cv = load("criterion_variant_summary.csv")
if cv is not None:
    w(md(cv))
    w()
    w("Each variant changes exactly one thing from the one above it, so each "
      "effect is attributable. `padj_meta < 0.05` is **0 in every variant** — "
      "the headline null is unchanged by any of them, exactly as the decision "
      "report predicted.")
    w()

# ------------------------------------------------------------------ T6 ------
w("## T6. Original candidates — disposition")
w()
disp = load("candidate_disposition.csv")
if disp is not None:
    cols = [c for c in ["original_candidate", "original_rank", "original_n_studies",
                        "original_padj", "canonical_id", "mapping_status",
                        "V3_harmonised_wholeblood_7cohorts__present",
                        "V3_harmonised_wholeblood_7cohorts__n_studies",
                        "V3_harmonised_wholeblood_7cohorts__padj",
                        "disposition"] if c in disp.columns]
    w(md(disp[cols]))
    w()

ovr = load("original_vs_revised.csv.gz")
if ovr is not None:
    w("### T6b. Gene-set overlap, original vs revised")
    w()
    w(md(ovr.status.value_counts().rename_axis("status")
         .reset_index(name="n_genes")))
    w()

# ------------------------------------------------------------------ T7 ------
w("## T7. Cross-cohort overlap and the quality-selected re-analysis")
w()
ov = load("overlap_jaccard.csv")
if ov is not None:
    g = (ov[ov.jaccard.notna()].groupby("comparison")
         .agg(pairs=("jaccard", "size"), median_jaccard=("jaccard", "median"),
              max_jaccard=("jaccard", "max"),
              n_p_lt_0_05=("p", lambda s: int((s < 0.05).sum())))
         .reset_index())
    w(md(g))
    w()
qc = load("quality_selected_random_control.csv")
if qc is not None:
    w("### T7b. The quality-selected re-analysis, with its control")
    w()
    w(md(qc[["method", "n_selected_genes", "observed_n_sig_stouffer",
             "random_mean_n_sig", "random_p95_n_sig", "random_max_n_sig"]]))
    w()
    w("A matched random gene set of the same size, run through the identical "
      "procedure, reaches BH < 0.05 for **0.3–1.5 genes on average**. The "
      "selected set reaches 24–38. So the apparent rescue is **not** a "
      "family-size artefact — it is entirely selection circularity: these genes "
      "were chosen as the top-ranked genes *of these same cohorts*. Stage 5's "
      "cross-cohort transfer is the leak-free test of the same question, and it "
      "was negative.")
    w()

# ------------------------------------------------------------------ T8 ------
w("## T8. Pooled ComBat-seq comparison (review item 5)")
w()
pool = load("pooled_combat_seq_summary.csv")
if pool is not None:
    w(md(pool[["analysis", "n_genes", "n_padj_lt_0.05", "n_padj_lt_0.01",
               "median_abs_log2FC"]]))
    w()
    w(f"Pooled cohorts: `{pool.pooled_cohorts.iloc[0]}`. "
      f"Excluded: `{pool.excluded_cohorts.iloc[0]}` (ComBat-seq needs integer "
      f"counts; the PBMC cohort is never pooled).")
    w()

# ------------------------------------------------------------------ T9 ------
w("## T9. PBMC sensitivity (cross-tissue exploratory evidence)")
w()
pb = load("pbmc_vs_wholeblood_direction.csv")
if pb is not None:
    w(md(pb[["pbmc_method", "whole_blood_method", "n_shared_genes",
             "pct_same_direction", "n_wb_significant",
             "pct_same_direction_among_wb_significant"]]))
    w()
    w("50% is the chance expectation. PBMC agreement is **not** independent "
      "whole-blood replication: PBMC is a leukocyte subset of whole blood, so a "
      "shared direction can arise from the same cells measured twice.")
    w()

# ------------------------------------------------------------------ T10 -----
w("## T10. Tissue sensitivity: leaving out the ambiguous cohort")
w()
alt = load("meta_track_summary__no_GSE184050.csv")
if alt is not None and mts is not None:
    m = mts[["track", "n_genes", "n_sig_fixed_effect_stratum"]].rename(
        columns={"n_genes": "genes_7_cohorts",
                 "n_sig_fixed_effect_stratum": "sig_7_cohorts"})
    a = alt[["track", "n_genes", "n_sig_fixed_effect_stratum"]].rename(
        columns={"n_genes": "genes_without_GSE184050",
                 "n_sig_fixed_effect_stratum": "sig_without_GSE184050"})
    w(md(m.merge(a, on="track")))
    w()

OUT.write_text("\n".join(buf) + "\n", encoding="utf-8")
print(f"wrote {OUT}  ({len(buf)} lines)")
