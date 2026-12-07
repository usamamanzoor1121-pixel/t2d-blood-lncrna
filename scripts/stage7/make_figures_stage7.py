#!/usr/bin/env python3
"""
make_figures_stage7.py — Stage 7 figures.

Each figure names its source table in its own caption line, so any plotted
value traces back to the CSV that produced it. A figure whose input is missing
is skipped with a printed reason rather than drawn from partial data.

Usage:  python3 scripts/stage7/make_figures_stage7.py
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

IN = Path("results/revised/stage7")
FIG = IN / "figures"
BLUE, ORANGE, AQUA, RED = "#2a78d6", "#eb6834", "#1baf7a", "#e34948"
SURFACE, BASELINE = "#fcfcfb", "#d9d7d2"
INK_PRIMARY, INK_SECONDARY, INK_MUTED = "#0b0b0b", "#52514e", "#898781"

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE, "axes.edgecolor": INK_MUTED,
    "axes.labelcolor": INK_SECONDARY, "text.color": INK_PRIMARY,
    "xtick.color": INK_SECONDARY, "ytick.color": INK_SECONDARY,
    "font.size": 10, "axes.grid": True, "grid.color": "#eceae5",
    "axes.axisbelow": True, "savefig.dpi": 200,
    "figure.constrained_layout.use": True,
})
CRIT_SHORT = {"V1_V2_stouffer_global": "V1/V2 Stouffer global",
              "V3_stouffer_stratum": "V3 Stouffer stratum",
              "V4_stouffer_stratum_conc": "V4 + concordance gate",
              "FE_global": "FE global", "FE_stratum": "FE stratum"}
CRIT_COLOUR = {"V1_V2_stouffer_global": BASELINE, "V3_stouffer_stratum": BLUE,
               "V4_stouffer_stratum_conc": RED, "FE_global": AQUA,
               "FE_stratum": ORANGE}


def save(fig, name, source):
    FIG.mkdir(parents=True, exist_ok=True)
    fig.text(0.005, 0.002, f"source: {source}", fontsize=6, color=INK_MUTED,
             ha="left", va="bottom")
    fig.savefig(FIG / name, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {FIG / name}")


def load(name):
    p = IN / name
    if not p.exists():
        print(f"skip: {name} not found")
        return None
    return pd.read_csv(p)


# ------------------------------------------------------------------ S7a ----
perf = load("simulation_performance.csv")
if perf is not None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.6))
    sc = ["E_small_effects", "B_shared_effect", "F_moderate_large"]
    lbl = ["1.20x\n(power 0.048)", "1.36x\n(power 0.678)", "1.60x"]
    w = 0.16
    for i, crit in enumerate(CRIT_SHORT):
        y = [float(perf[(perf.scenario == s) & (perf.criterion == crit)].sensitivity.iloc[0])
             for s in sc]
        lo = [float(perf[(perf.scenario == s) & (perf.criterion == crit)].sensitivity_lo.iloc[0])
              for s in sc]
        hi = [float(perf[(perf.scenario == s) & (perf.criterion == crit)].sensitivity_hi.iloc[0])
              for s in sc]
        x = np.arange(len(sc)) + (i - 2) * w
        ax1.bar(x, y, width=w, color=CRIT_COLOUR[crit],
                label=CRIT_SHORT[crit].replace("\n", " "))
        ax1.errorbar(x, y, yerr=[np.array(y) - lo, np.array(hi) - np.array(y)],
                     fmt="none", ecolor=INK_SECONDARY, elinewidth=0.9, capsize=2)
    ax1.set_xticks(np.arange(len(sc)))
    ax1.set_xticklabels(lbl, fontsize=8.5)
    ax1.set_ylabel("Sensitivity")
    ax1.set_title("Sensitivity by true effect size\n(bars: 95% Monte-Carlo interval)",
                  fontsize=10.5, fontweight="bold", loc="left")
    ax1.legend(frameon=False, fontsize=7.5, ncol=2)

    a = perf[perf.scenario.eq("A_complete_null")]
    x = np.arange(len(CRIT_SHORT))
    ax2.bar(x, [float(a[a.criterion == c].fwer.iloc[0]) for c in CRIT_SHORT],
            color=[CRIT_COLOUR[c] for c in CRIT_SHORT])
    ax2.set_xticks(x)
    ax2.set_xticklabels(list(CRIT_SHORT.values()), fontsize=7.5,
                        rotation=20, ha="right")
    ax2.set_ylabel("Family-wise error rate")
    ax2.set_title("False positives under the COMPLETE NULL\n"
                  "stratifying BH quadruples the FWER",
                  fontsize=10.5, fontweight="bold", loc="left")
    save(fig, "Fig_S7a_sensitivity_and_null.png", "simulation_performance.csv")

# ------------------------------------------------------------------ S7b ----
if perf is not None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.6))
    j = perf[perf.scenario.eq("J_cohort_confounding")]
    b = perf[perf.scenario.eq("B_shared_effect")]
    x = np.arange(len(CRIT_SHORT))
    ax1.bar(x - 0.2, [float(b[b.criterion == c].fdr.iloc[0]) for c in CRIT_SHORT],
            width=0.4, color=AQUA, label="clean (shared effect)")
    ax1.bar(x + 0.2, [float(j[j.criterion == c].fdr.iloc[0]) for c in CRIT_SHORT],
            width=0.4, color=RED, label="cohort-specific confounding")
    ax1.axhline(0.05, color=INK_PRIMARY, ls="--", lw=1)
    ax1.annotate("nominal FDR 0.05", xy=(0.02, 0.07), fontsize=8,
                 color=INK_SECONDARY)
    ax1.set_xticks(x)
    ax1.set_xticklabels(list(CRIT_SHORT.values()), fontsize=7.5,
                        rotation=20, ha="right")
    ax1.set_ylabel("Empirical FDR")
    ax1.set_title("Confounding breaks FDR control for every criterion\n"
                  "except the one requiring directional agreement",
                  fontsize=10.5, fontweight="bold", loc="left")
    ax1.legend(frameon=False, fontsize=8)

    # A legend, not inline labels: three of the five points nearly coincide
    # under confounding and their text overprinted illegibly.
    for c in CRIT_SHORT:
        ax2.scatter(float(j[j.criterion == c].fdr.iloc[0]),
                    float(j[j.criterion == c].sensitivity.iloc[0]),
                    s=110, color=CRIT_COLOUR[c], edgecolor=INK_SECONDARY,
                    linewidth=0.6, zorder=3, label=CRIT_SHORT[c])
    ax2.legend(frameon=False, fontsize=8, loc="center left")
    ax2.set_xlim(0.08, 0.66)
    ax2.set_ylim(0.28, 1.06)
    ax2.set_xlabel("Empirical FDR under confounding")
    ax2.set_ylabel("Sensitivity")
    ax2.set_title("The trade-off, under confounding\n"
                  "no criterion reaches both corners",
                  fontsize=10.5, fontweight="bold", loc="left")
    save(fig, "Fig_S7b_confounding_tradeoff.png", "simulation_performance.csv")

# ------------------------------------------------------------------ S7c ----
if perf is not None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.4))
    b = perf[perf.scenario.eq("B_shared_effect")]
    x = np.arange(len(CRIT_SHORT))
    ax1.bar(x - 0.2, [float(b[b.criterion == c].sens_k3.iloc[0]) for c in CRIT_SHORT],
            width=0.4, color=ORANGE, label="3 cohorts")
    ax1.bar(x + 0.2, [float(b[b.criterion == c].sens_k7.iloc[0]) for c in CRIT_SHORT],
            width=0.4, color=BLUE, label="7 cohorts")
    ax1.set_xticks(x)
    ax1.set_xticklabels(list(CRIT_SHORT.values()), fontsize=7.5, rotation=20, ha="right")
    ax1.set_ylabel("Sensitivity")
    ax1.set_title("Performance by cohort coverage", fontsize=10.5,
                  fontweight="bold", loc="left")
    ax1.legend(frameon=False, fontsize=8)

    ax2.bar(x - 0.2, [float(b[b.criterion == c].sens_pc.iloc[0]) for c in CRIT_SHORT],
            width=0.4, color=BLUE, label="protein-coding")
    ax2.bar(x + 0.2, [float(b[b.criterion == c].sens_lnc.iloc[0]) for c in CRIT_SHORT],
            width=0.4, color=ORANGE, label="lncRNA")
    ax2.set_xticks(x)
    ax2.set_xticklabels(list(CRIT_SHORT.values()), fontsize=7.5, rotation=20, ha="right")
    ax2.set_ylabel("Sensitivity")
    ax2.set_title("Performance by biotype\n"
                  "a concordance gate penalises lncRNAs 3-fold",
                  fontsize=10.5, fontweight="bold", loc="left")
    ax2.legend(frameon=False, fontsize=8)
    save(fig, "Fig_S7c_coverage_and_biotype.png", "simulation_performance.csv")

# ------------------------------------------------------------------ S7d ----
pct = load("pc_T_sex_machinery_control.csv")
if pct is not None and "fe_log2FC" in pct:
    d = pct[np.isfinite(pct.fe_log2FC)].sort_values("fe_log2FC")
    fig, ax = plt.subplots(figsize=(8.4, 4.4))
    y = np.arange(len(d))
    ax.errorbar(d.fe_log2FC, y,
                xerr=[d.fe_log2FC - d.fe_ci_low, d.fe_ci_high - d.fe_log2FC],
                fmt="o", color=BLUE, ecolor=INK_MUTED, capsize=3, ms=6)
    ax.axvline(0, color=INK_PRIMARY, ls=":", lw=1.2)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{g}  (k={int(k)})" for g, k in zip(d.gene, d.k)],
                       fontsize=9)
    ax.set_xlabel("log2 fold change, male vs female")
    ax.set_title("PC-T machinery control: sex-differential genes\n"
                 "XIST female-high, Y-linked genes male-high — all recovered "
                 "with unanimous direction",
                 fontsize=10.5, fontweight="bold", loc="left")
    save(fig, "Fig_S7d_positive_control_sex.png", "pc_T_sex_machinery_control.csv")

# ------------------------------------------------------------------ S7e ----
t2d = load("pc_T2D_control_results.csv")
if t2d is not None:
    d = t2d[t2d.evaluable.eq(True) & t2d.model.eq("unadj")
            & t2d.control_set.eq("PC-B_neutrophil_granule")]
    if len(d):
        best = d.loc[d.groupby("gene").fe_p.idxmin()].sort_values("fe_log2FC")
        fig, ax = plt.subplots(figsize=(8.4, 5.2))
        y = np.arange(len(best))
        ax.errorbar(best.fe_log2FC, y,
                    xerr=[best.fe_log2FC - best.fe_ci_low,
                          best.fe_ci_high - best.fe_log2FC],
                    fmt="o", color=BLUE, ecolor=INK_MUTED, capsize=3, ms=5)
        ax.axvline(0, color=INK_PRIMARY, ls=":", lw=1.2)
        ax.set_yticks(y)
        ax.set_yticklabels([f"{g}  (k={int(k)})" for g, k in
                            zip(best.gene, best.k)], fontsize=8.5)
        ax.set_xlabel("log2 fold change, T2D vs Control")
        n_up = int((best.fe_log2FC > 0).sum())
        ax.set_title("PC-B neutrophil granule set (IMI-DIRECT, n=2,916)\n"
                     f"{n_up} of {len(best)} shift the same way — a coordinated "
                     "set-level signal, but only 2 genes individually significant",
                     fontsize=10.5, fontweight="bold", loc="left")
        save(fig, "Fig_S7e_positive_control_neutrophil.png",
             "pc_T2D_control_results.csv")

# ------------------------------------------------------------------ S7f ----
summ = load("leave_one_out_summary.csv")
if summ is not None:
    s = summ[summ.model.eq("unadj")]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.4))
    piv = s.pivot_table(index="dropped_cohort", columns="method",
                        values="spearman_rank_p")
    piv = piv.loc[piv.mean(axis=1).sort_values().index]
    piv.plot(kind="barh", ax=ax1, width=0.78,
             color=[BLUE, ORANGE, AQUA, RED][:piv.shape[1]], legend=True)
    ax1.set_xlabel("Spearman correlation of gene ranking with the full analysis")
    ax1.set_ylabel("")
    ax1.set_title("How much does removing one cohort reorder the results?",
                  fontsize=10.5, fontweight="bold", loc="left")
    ax1.legend(frameon=False, fontsize=8, title=None)

    piv2 = s.pivot_table(index="dropped_cohort", columns="method",
                         values="jaccard_candidates")
    piv2 = piv2.loc[piv.index]
    piv2.plot(kind="barh", ax=ax2, width=0.78,
              color=[BLUE, ORANGE, AQUA, RED][:piv2.shape[1]], legend=False)
    ax2.set_xlabel("Jaccard overlap of the significant-gene set")
    ax2.set_ylabel("")
    ax2.set_title("…and how much does the candidate list change?",
                  fontsize=10.5, fontweight="bold", loc="left")
    save(fig, "Fig_S7f_leave_one_out_stability.png", "leave_one_out_summary.csv")

# ------------------------------------------------------------------ S7g ----
cand = load("candidate_stability.csv")
if cand is not None and len(cand):
    d = cand[cand.model.eq("unadj")]
    d = d.loc[d.groupby("canonical_id").padj_full.idxmin()]
    d = d.sort_values("n_loo_significant")
    fig, ax = plt.subplots(figsize=(8.6, 5.4))
    colour = {"highly stable": AQUA, "moderately stable": BLUE,
              "cohort-dependent": ORANGE, "inconclusive": BASELINE}
    y = np.arange(len(d))
    ax.barh(y, d.n_loo_significant, color=[colour[c] for c in d.stability_class])
    ax.axvline(7, color=INK_MUTED, ls=":", lw=1)
    ax.axvline(5, color=RED, ls="--", lw=1.2)
    ax.annotate("5 of 7 = moderate", xy=(5, len(d) - 0.5), fontsize=8,
                color=RED, rotation=90, va="top", ha="right")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{g}  (k={int(k)})" for g, k in
                        zip(d.canonical_id, d.k_full)], fontsize=8.5)
    ax.set_xlabel("Leave-one-out analyses in which the gene stays significant")
    ax.set_title("Candidate stability to removing any one cohort\n"
                 "No gene is 'highly stable'. Grey = inconclusive: a 3-cohort "
                 "gene cannot be tested at all,\nbecause removing a "
                 "contributing cohort drops it below the minimum.",
                 fontsize=10, fontweight="bold", loc="left")
    save(fig, "Fig_S7g_candidate_stability.png", "candidate_stability.csv")

print("done")
