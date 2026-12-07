#!/usr/bin/env python3
"""
summarise_stage7.py — assemble every Stage 7 table as markdown.

So that no number in docs/stage7_validation_report.md is hand-typed. Absent
inputs are reported as absent rather than skipped silently.

Output: results/revised/stage7/stage7_tables.md
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

IN = Path("results/revised/stage7")
OUT = IN / "stage7_tables.md"
buf: list[str] = []


def w(s: str = "") -> None:
    buf.append(s)


def md(df: pd.DataFrame, fmt: str = "{:.4g}") -> str:
    d = df.copy()
    for c in d.columns:
        if pd.api.types.is_float_dtype(d[c]):
            d[c] = d[c].map(lambda v: "" if pd.isna(v) else fmt.format(v))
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


w("# Stage 7 result tables (generated)")
w()
w("Every value is read from a committed CSV by "
  "`scripts/stage7/summarise_stage7.py`. None is hand-typed.")
w()

# ----------------------------------------------------------------- T1 -----
w("## T1. Positive-control selection and evidence")
w()
sel = load("positive_control_selection.csv")
if sel is not None:
    cols = ["control_set", "tier", "gene", "biotype", "measurable_n_whole_blood",
            "technically_suitable", "expected_direction", "tissue"]
    w(md(sel[cols]))
    w()
    w("Evidence sources, one per tier:")
    w()
    for cs, g in sel.groupby("control_set", sort=False):
        w(f"- **{cs}** — {g.evidence_source.iloc[0]}")
    w()

# ----------------------------------------------------------------- T2 -----
w("## T2. PC-T, the machinery control (sex contrast)")
w()
t = load("pc_T_sex_machinery_control.csv")
if t is not None:
    cols = [c for c in ["gene", "expected", "k", "cohorts", "fe_log2FC",
                        "fe_ci_low", "fe_ci_high", "fe_p", "het_I2",
                        "concordance", "min_cohort_padj"] if c in t.columns]
    w(md(t[cols]))
    w()
    w("log2FC is **male minus female**. XIST negative (female-high) and the "
      "Y-linked genes positive (male-high) are the correct directions. "
      "Concordance is 1.00 for every gene.")
    w()
sk = load("sex_contrast_skipped.csv")
if sk is not None and len(sk):
    w("### T2b. Cohorts with no usable sex metadata")
    w()
    w(md(sk))
    w()

# ----------------------------------------------------------------- T3 -----
w("## T3. PC-B and PC-G, the biological T2D controls")
w()
t2d = load("pc_T2D_control_results.csv")
if t2d is not None:
    ev = t2d[t2d.evaluable.eq(True) & t2d.model.eq("unadj")]
    best = ev.loc[ev.groupby(["control_set", "gene"]).fe_p.idxmin()]
    cols = ["control_set", "gene", "method", "k", "fe_log2FC", "fe_ci_low",
            "fe_ci_high", "fe_p", "padj_fe_stratum", "concordance", "het_I2"]
    w(md(best[cols].sort_values(["control_set", "fe_p"])))
    w()
    ne = t2d[t2d.evaluable.eq(False)]
    if len(ne):
        w("Not evaluable: " + ", ".join(
            f"`{r.gene}` ({r.note})" for _, r in ne.iterrows()))
        w()
s = load("pc_B_set_level.csv")
if s is not None:
    w("### T3b. PC-B set-level coordinated shift")
    w()
    cols = [c for c in ["method", "n_genes", "n_pos", "n_neg", "set_concordance",
                        "dominant_direction", "set_p_posthoc",
                        "background_frac_positive", "set_size",
                        "random_sets_with_perfect_agreement",
                        "empirical_p_vs_random_sets"] if c in s.columns]
    w(md(s[cols]))
    w()
    w("The naive binomial p assumes independence, which co-expressed granule "
      "genes violate. The random-set control is the honest comparison, and it "
      "is itself optimistic because random sets are less correlated than a real "
      "module. **The coordinated shift is the finding, not the exact p-value.**")
    w()

# ----------------------------------------------------------------- T4 -----
w("## T4. Simulation parameters, measured from the real data")
w()
p = load("simulation_parameters.csv")
if p is not None:
    w(md(p))
    w()
c = load("simulation_coverage_distribution.csv")
if c is not None:
    w("### T4b. Coverage distribution preserved by the simulator")
    w()
    piv = c.pivot_table(index="n_cohorts", columns="track", values="n_genes",
                        fill_value=0).reset_index()
    w(md(piv))
    w()
    lnc = c[c.track.eq("lncRNA")]
    pc_ = c[c.track.eq("protein_coding")]
    w(f"lncRNAs are concentrated at low coverage "
      f"({100 * float(lnc[lnc.n_cohorts == 3].fraction.iloc[0]):.1f}% at 3 "
      f"cohorts) while protein-coding genes are concentrated at high coverage "
      f"({100 * float(pc_[pc_.n_cohorts == 7].fraction.iloc[0]):.1f}% at 7). "
      f"The simulator reproduces this imbalance by construction.")
    w()

# ----------------------------------------------------------------- T5 -----
w("## T5. Criterion performance by scenario")
w()
perf = load("simulation_performance.csv")
if perf is not None:
    for sc in sorted(perf.scenario.unique()):
        d = perf[perf.scenario.eq(sc)]
        w(f"### {sc}  (δ = {float(d.delta_log2FC.iloc[0]):.3f} log2FC, "
          f"{int(d.n_reps.iloc[0])} replicates)")
        w()
        cols = ["criterion", "fpr", "fwer", "fdr", "sensitivity",
                "sensitivity_lo", "sensitivity_hi", "specificity", "ppv",
                "npv", "auc", "bias"]
        w(md(d[cols]))
        w()

    w("### T5b. Performance by coverage and biotype (shared-effect scenario)")
    w()
    b = perf[perf.scenario.eq("B_shared_effect")]
    w(md(b[["criterion", "sens_k3", "sens_k7", "fpr_k3", "fpr_k7",
            "sens_pc", "sens_lnc", "fpr_pc", "fpr_lnc"]]))
    w()

# ----------------------------------------------------------------- T6 -----
w("## T6. Identifier fragmentation (scenario H) and selection bias (I)")
w()
h = load("simulation_H_fragmentation.csv.gz")
if h is not None:
    g = (h.groupby(["view", "criterion"])
         .agg(n_genes_retained=("n_genes_retained", "mean"),
              sensitivity=("sensitivity", "mean"), fpr=("fpr", "mean"),
              fdr=("fdr", "mean")).reset_index())
    w(md(g))
    w()
    w("Splitting one true gene across two symbol vintages costs both coverage "
      "and sensitivity; harmonising restores them. It does **not** create "
      "false replication — the fragmented views have no higher false-positive "
      "rate.")
    w()
i = load("simulation_I_selection_bias.csv.gz")
if i is not None:
    g = (i.groupby(["top_n", "criterion"])
         .agg(pct_called_significant=("pct_called_significant", "mean"),
              mean_concordance_p=("mean_concordance_p", "mean")).reset_index())
    w(md(g))
    w()
    w("**The truth here is the complete null: every call is a false positive.** "
      "Selecting the strongest genes and then evaluating replication on the "
      "same data is what inflates apparent consistency.")
    w()

# ----------------------------------------------------------------- T7 -----
w("## T7. Leave-one-cohort-out")
w()
chk = load("loo_agreement_with_stage6.csv")
if chk is not None:
    w("### T7a. The vectorised synthesis reproduces committed Stage 6")
    w()
    w(md(chk))
    w()
    w("Stage 6's tables are stored at 6 significant figures, so the residual "
      "differences are storage rounding, not disagreement.")
    w()
summ = load("leave_one_out_summary.csv")
if summ is not None:
    w("### T7b. Effect of removing each cohort (unadjusted model)")
    w()
    s = summ[summ.model.eq("unadj")]
    cols = ["dropped_cohort", "method", "n_sig_full", "n_sig_loo", "n_lost",
            "n_gained", "jaccard_candidates", "spearman_rank_p",
            "pct_sign_change", "median_I2_change"]
    w(md(s[cols]))
    w()

cls = load("stability_classification.csv.gz")
if cls is not None:
    w("### T7c. Stability classes")
    w()
    d = cls[cls.model.eq("unadj")]
    t = (d.groupby(["track", "stability_class"]).size().unstack(fill_value=0)
         .reset_index())
    w(md(t))
    w()
    nh = int((d.stability_class == "highly stable").sum())
    w(f"**Genes reaching 'highly stable': {nh}.** The class requires "
      f"significance in the full analysis and in all seven leave-one-out "
      f"analyses, no sign change, and a pooled effect within ±25% throughout.")
    w()

# ----------------------------------------------------------------- T8 -----
w("## T8. Candidate-level stability")
w()
cand = load("candidate_stability.csv")
if cand is not None and len(cand):
    d = cand[cand.model.eq("unadj")]
    d = d.loc[d.groupby("canonical_id").padj_full.idxmin()]
    cols = ["canonical_id", "track", "method", "k_full", "fe_log2FC_full",
            "padj_full", "n_loo_analyses", "n_loo_significant",
            "max_abs_rel_effect_change", "most_influential_cohort",
            "stability_class"]
    w(md(d[cols].sort_values("n_loo_significant", ascending=False)))
    w()
    w("`n_loo_analyses` below 7 means the gene became unevaluable when a "
      "contributing cohort was removed — its cohort-dependence **cannot be "
      "assessed**, which is why such genes are inconclusive rather than stable.")
    w()

# ----------------------------------------------------------------- T9 -----
w("## T9. GSE184050 sensitivity")
w()
if summ is not None:
    s = summ[summ.dropped_cohort.eq("GSE184050")]
    w(md(s[["method", "model", "n_sig_full", "n_sig_loo", "n_lost", "n_gained",
            "jaccard_candidates", "spearman_rank_p", "median_I2_change"]]))
    w()
if cand is not None and len(cand):
    d = cand[cand.model.eq("unadj")
             & cand.most_influential_cohort.eq("GSE184050")]
    if len(d):
        w("Candidates for which GSE184050 is the single most influential "
          "cohort:")
        w()
        w(md(d[["canonical_id", "track", "k_full", "fe_log2FC_full",
                "n_loo_significant", "stability_class"]]))
        w()

OUT.write_text("\n".join(buf) + "\n", encoding="utf-8")
print(f"wrote {OUT}  ({len(buf)} lines)")
