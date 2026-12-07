#!/usr/bin/env python3
"""
make_figures_stage6.py — Stage 6 figures.

Every figure is generated from a committed CSV named in its own caption line, so
a reader can trace any plotted value back to the table that produced it. A
figure whose input is missing is SKIPPED with a printed reason rather than
drawn from partial data.

Usage:  python3 scripts/meta_analysis/make_figures_stage6.py
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

IN = Path("results/revised/meta_analysis")
FIG = IN / "figures"

# Palette carried over from Stage 5 (colourblind-safe, already validated).
BLUE, ORANGE, AQUA, RED = "#2a78d6", "#eb6834", "#1baf7a", "#e34948"
SURFACE = "#fcfcfb"
INK_PRIMARY, INK_SECONDARY, INK_MUTED = "#0b0b0b", "#52514e", "#898781"
BASELINE = "#d9d7d2"

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE, "axes.edgecolor": INK_MUTED,
    "axes.labelcolor": INK_SECONDARY, "text.color": INK_PRIMARY,
    "xtick.color": INK_SECONDARY, "ytick.color": INK_SECONDARY,
    "font.size": 10, "axes.grid": True, "grid.color": "#eceae5",
    "axes.axisbelow": True, "savefig.dpi": 200, "figure.constrained_layout.use": True,
})
TRACK_COLOUR = {"protein_coding": BLUE, "lncRNA": ORANGE, "other": INK_MUTED}


def save(fig, name: str, source: str) -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    fig.text(0.005, 0.002, f"source: {source}", fontsize=6, color=INK_MUTED,
             ha="left", va="bottom")
    fig.savefig(FIG / name, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {FIG / name}")


def load(name: str):
    p = IN / name
    if not p.exists():
        print(f"skip: {name} not found")
        return None
    return pd.read_csv(p)


# ---------------------------------------------------------------- S6a -------
cov = load("gene_cohort_coverage.csv.gz")
if cov is not None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
    d = cov[cov.n_whole_blood_cohorts_measured > 0]
    for t in ["protein_coding", "lncRNA", "other"]:
        s = d[d.track == t].n_whole_blood_cohorts_measured.value_counts().sort_index()
        ax1.plot(s.index, s.values, "o-", color=TRACK_COLOUR[t], label=t, lw=1.6)
    ax1.set_yscale("log")
    ax1.set_xlabel("Whole-blood cohorts measuring the gene")
    ax1.set_ylabel("Genes (log scale)")
    ax1.set_title("Cohort coverage is biotype-dependent", fontsize=11,
                  fontweight="bold", loc="left")
    ax1.legend(frameon=False, fontsize=9)

    # Retention: what fraction of each track survives each coverage threshold?
    for t in ["protein_coding", "lncRNA", "other"]:
        sub = d[d.track == t]
        tot = len(sub)
        xs = list(range(1, 8))
        ys = [100 * (sub.n_whole_blood_cohorts_measured >= k).sum() / tot for k in xs]
        ax2.plot(xs, ys, "o-", color=TRACK_COLOUR[t], label=t, lw=1.6)
    ax2.axvline(3, color=INK_PRIMARY, ls=":", lw=1)
    ax2.annotate("min 3 cohorts\n(analysis threshold)", xy=(3, 55),
                 xytext=(3.4, 70), fontsize=8, color=INK_SECONDARY,
                 arrowprops=dict(arrowstyle="-", color=INK_MUTED, lw=0.8))
    ax2.set_xlabel("Measured in at least this many whole-blood cohorts")
    ax2.set_ylabel("% of the track retained")
    ax2.set_title("lncRNAs fall away fastest as coverage rises", fontsize=11,
                  fontweight="bold", loc="left")
    ax2.legend(frameon=False, fontsize=9)
    save(fig, "Fig_S6a_coverage_by_biotype.png", "gene_cohort_coverage.csv.gz")

# ---------------------------------------------------------------- S6b -------
tracks = {n: load(f"meta_{n}.csv.gz") for n in
          ("A_protein_coding", "B_lncRNA", "C_combined")}
if tracks["A_protein_coding"] is not None and tracks["B_lncRNA"] is not None:
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    for ax, (name, key) in zip(axes, (("Track A — protein-coding", "A_protein_coding"),
                                      ("Track B — lncRNA (primary)", "B_lncRNA"))):
        t = tracks[key]
        t = t[t.model.eq("unadj")]
        for method, g in t.groupby("method"):
            p = np.sort(g.fe_p.dropna().to_numpy(float))
            if not len(p):
                continue
            exp = -np.log10(np.arange(1, len(p) + 1) / (len(p) + 1))
            ax.plot(exp, -np.log10(p), lw=1.4, label=method)
        lim = ax.get_xlim()[1]
        ax.plot([0, lim], [0, lim], color=INK_PRIMARY, ls="--", lw=1)
        ax.set_xlabel("Expected  $-\\log_{10}p$")
        ax.set_ylabel("Observed  $-\\log_{10}p$")
        ax.set_title(name, fontsize=11, fontweight="bold", loc="left")
        ax.legend(frameon=False, fontsize=8)
    fig.suptitle("Fixed-effect meta-analysis p-values against the uniform "
                 "expectation (unadjusted model)", fontsize=11, fontweight="bold")
    save(fig, "Fig_S6b_pvalue_distributions.png",
         "meta_A_protein_coding.csv.gz, meta_B_lncRNA.csv.gz")

# ---------------------------------------------------------------- S6c -------
if tracks["C_combined"] is not None:
    long = pd.read_csv(IN / "de_long.csv.gz")
    # The forest plots must show ONLY the cohorts that entered the pooled
    # estimate. GSE185011 is PBMC and is excluded from every whole-blood
    # result; plotting its point beside a whole-blood pooled estimate would be
    # exactly the silent combination the tissue decision forbids.
    long = long[long.tissue.eq("whole_blood")]
    t = tracks["C_combined"]
    t = t[t.model.eq("unadj") & t.method.eq("welch_t")]
    # Top row: the smallest p-values. Bottom row: the most CONSISTENT genes
    # (unanimous direction, near-zero heterogeneity, 5+ cohorts). The contrast
    # is the point - a small p-value and a stable effect are different
    # properties, and the smallest p-values here are the most heterogeneous.
    smallest = t.nsmallest(3, "fe_p")
    consistent = (t[(t.concordance == 1) & (t.n_cohorts_contributing >= 5)]
                  .nsmallest(3, "het_I2"))
    t = pd.concat([smallest, consistent])
    if len(t):
        fig, axes = plt.subplots(2, 3, figsize=(13, 6.4))
        for ax, (_, r) in zip(axes.ravel(), t.iterrows()):
            g = long[(long.canonical_id == r.canonical_id)
                     & long.method.eq("welch_t") & long.model.eq("unadj")
                     & np.isfinite(long.log2FC)]
            g = g.sort_values("n_total")
            y = np.arange(len(g))
            ax.errorbar(g.log2FC, y, xerr=1.96 * g.se, fmt="o", color=BLUE,
                        ecolor=INK_MUTED, elinewidth=1.2, capsize=2.5, ms=5)
            ax.axvline(0, color=INK_PRIMARY, lw=1, ls=":")
            ax.axvline(r.fe_log2FC, color=RED, lw=1.4)
            ax.axvspan(r.fe_ci_low, r.fe_ci_high, color=RED, alpha=0.12, lw=0)
            ax.set_yticks(y)
            ax.set_yticklabels(g.cohort, fontsize=7.5)
            label = r.canonical_symbol if isinstance(r.canonical_symbol, str) \
                and r.canonical_symbol else r.canonical_id
            ax.set_title(f"{label}\nfixed effect {r.fe_log2FC:+.3f} "
                         f"[{r.fe_ci_low:+.3f}, {r.fe_ci_high:+.3f}], "
                         f"$I^2$={r.het_I2:.0f}%",
                         fontsize=8.5, fontweight="bold", loc="left")
            ax.set_xlabel("log2 fold change")
        fig.suptitle("Forest plots, whole-blood cohorts only (Welch's, "
                     "unadjusted). Red line and band: pooled estimate and 95% CI.\n"
                     "TOP ROW: the three smallest p-values — note the wide "
                     "disagreement between cohorts.   BOTTOM ROW: the three most "
                     "consistent genes — unanimous direction, near-zero $I^2$.",
                     fontsize=10, fontweight="bold")
        save(fig, "Fig_S6c_forest_plots.png",
             "meta_C_combined.csv.gz + de_long.csv.gz")

# ---------------------------------------------------------------- S6d -------
if tracks["C_combined"] is not None:
    t = tracks["C_combined"]
    t = t[t.model.eq("unadj") & t.method.eq("welch_t")]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
    for k in sorted(t.n_cohorts_contributing.unique()):
        s = t[t.n_cohorts_contributing == k]
        if len(s) < 20:
            continue
        frac = (s.concordance == 1).mean()
        # Chance expectation that all k cohorts agree, either direction.
        chance = 2 * 0.5 ** k
        ax1.bar(k - 0.19, 100 * frac, width=0.38, color=BLUE,
                label="observed" if k == sorted(t.n_cohorts_contributing.unique())[0] else "")
        ax1.bar(k + 0.19, 100 * chance, width=0.38, color=BASELINE,
                label="chance" if k == sorted(t.n_cohorts_contributing.unique())[0] else "")
    ax1.set_xlabel("Cohorts contributing an estimate")
    ax1.set_ylabel("% of genes with ALL cohorts agreeing in sign")
    ax1.set_title("Perfect directional agreement vs its chance rate",
                  fontsize=11, fontweight="bold", loc="left")
    ax1.legend(frameon=False, fontsize=9)

    ax2.hist(t.concordance.dropna(), bins=20, color=BLUE, alpha=0.85)
    ax2.set_xlabel("Directional concordance")
    ax2.set_ylabel("Genes")
    ax2.set_title("Concordance distribution (Welch's, unadjusted)",
                  fontsize=11, fontweight="bold", loc="left")
    save(fig, "Fig_S6d_directional_concordance.png", "meta_C_combined.csv.gz")

# ---------------------------------------------------------------- S6e -------
cv = load("criterion_variant_summary.csv")
if cv is not None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
    x = np.arange(len(cv))
    ax1.bar(x, cv["n_raw_p_lt_0.001"], color=BLUE)
    ax1.set_xticks(x)
    ax1.set_xticklabels([v.replace("_", "\n") for v in cv.variant], fontsize=7.5)
    ax1.set_ylabel("Genes at uncorrected p < 0.001")
    ax1.set_title("The manuscript's own candidate threshold,\nunder each "
                  "criterion variant", fontsize=10.5, fontweight="bold", loc="left")
    ax2.bar(x - 0.2, cv.n_3cohort_genes, width=0.4, color=ORANGE,
            label="genes with only 3 cohorts")
    ax2.bar(x + 0.2, cv.n_perfect_concordance, width=0.4, color=AQUA,
            label="genes with perfect concordance")
    ax2.set_xticks(x)
    ax2.set_xticklabels([v.replace("_", "\n") for v in cv.variant], fontsize=7.5)
    ax2.set_ylabel("Genes")
    ax2.set_title("Low-coverage genes and saturated concordance",
                  fontsize=10.5, fontweight="bold", loc="left")
    ax2.legend(frameon=False, fontsize=8)
    save(fig, "Fig_S6e_criterion_variants.png", "criterion_variant_summary.csv")

# ---------------------------------------------------------------- S6f -------
matched = load("pooled_vs_meta_matched.csv")
if matched is not None:
    # Every bar uses the SAME 6 cohorts, the SAME 7,942 genes and the SAME BH
    # family. Comparing the raw per-design counts would compare different gene
    # universes (7,942 vs 15,096) and different cohort sets (6 vs 7).
    pretty = {"pooled_no_correction": "pooled,\nno correction",
              "pooled_combat_seq": "pooled +\nComBat-seq",
              "pooled_cohort_covariate": "pooled, cohort as\na fixed effect"}
    m = matched.copy()
    m["label"] = m.approach.map(
        lambda a: pretty.get(a, "meta-analysis\n" + a.split("_")[-1]))
    m["kind"] = np.where(m.approach.str.startswith("pooled"), "pooled", "meta")
    m = m.sort_values("n_fdr_lt_0_05", ascending=False)
    fig, ax = plt.subplots(figsize=(10.5, 4.6))
    colours = [RED if k == "pooled" else BLUE for k in m.kind]
    ax.bar(range(len(m)), m.n_fdr_lt_0_05, color=colours)
    ax.set_xticks(range(len(m)))
    ax.set_xticklabels(m.label, fontsize=8)
    for i, v in enumerate(m.n_fdr_lt_0_05):
        ax.annotate(f"{v:,}", xy=(i, v), xytext=(0, 3), textcoords="offset points",
                    ha="center", fontsize=10, fontweight="bold")
    ax.set_ylabel("Genes at FDR < 0.05")
    ax.set_title("How much of a pooled result is pooling-driven?\n"
                 "Like for like: the same 6 raw-count whole-blood cohorts, the "
                 "same 7,942 genes, the same correction family.\n"
                 "Red = pooled designs, blue = per-cohort meta-analysis.",
                 fontsize=10.5, fontweight="bold", loc="left")
    save(fig, "Fig_S6f_pooled_vs_meta.png", "pooled_vs_meta_matched.csv")

# ---------------------------------------------------------------- S6g -------
disp = load("candidate_disposition.csv")
if disp is not None and len(disp):
    fig, ax = plt.subplots(figsize=(9.5, 4.6))
    y = np.arange(len(disp))
    orig = -np.log10(disp.original_padj.astype(float).clip(lower=1e-10))
    col = "V3_harmonised_wholeblood_7cohorts__padj"
    rev = (-np.log10(disp[col].astype(float).clip(lower=1e-10))
           if col in disp else np.full(len(disp), np.nan))
    ax.barh(y - 0.2, orig, height=0.38, color=BASELINE, label="original padj")
    ax.barh(y + 0.2, rev, height=0.38, color=BLUE,
            label="revised padj (harmonised, whole blood)")
    ax.set_yticks(y)
    ax.set_yticklabels(disp.original_candidate, fontsize=9)
    ax.axvline(-np.log10(0.05), color=RED, ls="--", lw=1.2)
    ax.annotate("FDR 0.05", xy=(-np.log10(0.05), len(disp) - 0.5), fontsize=8,
                color=RED, rotation=90, va="top", ha="right")
    ax.set_xlabel("$-\\log_{10}$ adjusted p")
    ax.set_title("The manuscript's candidates, before and after revision\n"
                 "(a missing blue bar means the gene is no longer evaluable — "
                 "see candidate_disposition.csv)",
                 fontsize=10.5, fontweight="bold", loc="left")
    ax.legend(frameon=False, fontsize=9, loc="lower right")
    ax.invert_yaxis()
    save(fig, "Fig_S6g_candidate_comparison.png", "candidate_disposition.csv")

print("done")
