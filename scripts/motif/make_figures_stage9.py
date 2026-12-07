#!/usr/bin/env python3
"""
make_figures_stage9.py — Stage 9 figures.

Each figure names its source table in its own caption line, so any plotted value
traces back to the TSV that produced it. A figure whose input is missing is
skipped with a printed reason rather than drawn from partial data.

The rule carried over from Stage 8: a figure is drawn only where it carries
information. For Stage 9 that mostly means showing *how unremarkable* the motif
matches are, because that is the result - so the central figure is the
observed-versus-background comparison, not a ranked list of hits.

Usage:  python3 scripts/motif/make_figures_stage9.py
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

IN = Path("results/revised/stage9")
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


def save(fig, name, source):
    FIG.mkdir(parents=True, exist_ok=True)
    fig.text(0.005, 0.002, f"source: {source}", fontsize=6, color=INK_MUTED,
             ha="left", va="bottom")
    fig.savefig(FIG / name, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {FIG / name}")


def load(name, sep="\t"):
    p = IN / name
    if not p.exists():
        print(f"skip: {name} not found")
        return None
    return pd.read_csv(p, sep=sep)


# -------------------------------------------------------------------- S9a ---
# Motif saturation: how much of the database clears the threshold in every
# promoter, and how little of it the original reported.
per = load("trackA_per_gene.tsv")
if per is not None and len(per):
    d = per.sort_values("n_motifs_above_threshold")
    y = np.arange(len(d))
    fig, ax = plt.subplots(figsize=(9.6, 0.46 * len(d) + 2.4))
    ax.barh(y, [769] * len(d), color="#f1efea", edgecolor=INK_MUTED,
            linewidth=0.5, label="HOCOMOCO v11 database (769 motifs)")
    ax.barh(y, d.n_motifs_above_threshold, color=BLUE, edgecolor=INK_MUTED,
            linewidth=0.5, label="clear the 0.85 threshold")
    ax.barh(y, d["n_motifs_at_score_1.0"], color=ORANGE, edgecolor=INK_MUTED,
            linewidth=0.5, height=0.52, label="perfect consensus match (score 1.0)")
    ax.barh(y, d.n_retained_by_original_rule, color=RED, edgecolor=INK_MUTED,
            linewidth=0.5, height=0.24, label="reported by the original (top 10)")
    for yi, (_, r) in zip(y, d.iterrows()):
        ax.text(r.n_motifs_above_threshold + 12, yi,
                f"{int(r.n_motifs_above_threshold)} "
                f"({r.pct_database_above_threshold}%)",
                va="center", fontsize=7.6, color=INK_SECONDARY)
    ax.set_yticks(y)
    ax.set_yticklabels(d.gene, fontsize=9)
    ax.set_xlabel("number of HOCOMOCO v11 motifs")
    ax.set_xlim(0, 820)
    ax.set_title("S9a. Motif matches are not scarce: 7.5-10.4% of the whole "
                 "database clears the threshold in every promoter\n"
                 "Each promoter is 2,201 bp. The original reported 10 motifs per "
                 "gene, from 58-80 that qualified.", fontsize=10.5, loc="left")
    ax.legend(frameon=False, fontsize=8.4, loc="upper center",
              bbox_to_anchor=(0.5, -0.10), ncol=2)
    save(fig, "Fig_S9a_motif_saturation.png", "trackA_per_gene.tsv")

# -------------------------------------------------------------------- S9b ---
# Observed vs dinucleotide-shuffled background, per tested set.
enr = load("motif_enrichment_results.tsv")
if enr is not None and len(enr) and "poisson_binomial_p_adj_BH" in enr.columns:
    # THE CENTRAL COMPARISON. Against shuffled DNA the 60-gene set looks richly
    # enriched; against real promoters it is unremarkable. The first panel is
    # what "enrichment versus a random-sequence null" buys you, the second is
    # the question actually being asked.
    d = enr[enr.set_id.eq("B1_stability_60")]
    if len(d):
        n = int(d.n_genes_in_set.iloc[0])
        nbg = int(d.background_promoters_n.iloc[0])
        sig_sh = int(d.significant_poisson_binomial.sum())
        sig_bg = int(d.significant_promoter.sum())
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.9))

        ax1.scatter(d.shuffle_expected_hits, d.n_genes_with_hit, s=13,
                    c=np.where(d.significant_poisson_binomial, RED, BLUE),
                    alpha=0.6, edgecolor="none")
        lim = max(float(d.n_genes_with_hit.max()),
                  float(d.shuffle_expected_hits.max())) * 1.08 + 0.5
        ax1.plot([0, lim], [0, lim], color=BASELINE, lw=1.3, zorder=0)
        ax1.set_xlim(0, lim)
        ax1.set_ylim(0, lim)
        ax1.set_xlabel(f"expected hits among {n} genes\n"
                       f"(dinucleotide-shuffled promoters)")
        ax1.set_ylabel(f"observed hits among {n} genes")
        ax1.set_title(f"vs shuffled DNA — {sig_sh} motifs at BH<0.05\n"
                      f"i.e. real promoters are not random sequence",
                      fontsize=9.4)

        obs_frac = d.n_genes_with_hit / n
        ax2.scatter(d.background_hit_fraction, obs_frac, s=13,
                    c=np.where(d.significant_promoter, RED, AQUA), alpha=0.6,
                    edgecolor="none")
        ax2.plot([0, 1], [0, 1], color=BASELINE, lw=1.3, zorder=0)
        ax2.set_xlim(0, 1)
        ax2.set_ylim(0, 1)
        ax2.set_xlabel(f"fraction of {nbg} real background promoters with a hit")
        ax2.set_ylabel(f"fraction of the {n} genes with a hit")
        ax2.set_title(f"vs real promoters — {sig_bg} motifs at BH<0.05\n"
                      f"i.e. this gene set is unremarkable among promoters",
                      fontsize=9.4)

        fig.suptitle("S9b. The background decides the answer "
                     "(primary set: the 60 stability-filtered genes)\n"
                     "Red = survives Benjamini-Hochberg over all 769 motifs.",
                     fontsize=10.5, x=0.01, ha="left")
        save(fig, "Fig_S9b_observed_vs_background.png",
             "motif_enrichment_results.tsv")

    # Per-set counts under both backgrounds, so no set is summarised by one number.
    s = (enr.groupby("set_id")
         .agg(n_genes=("n_genes_in_set", "max"),
              shuffle=("significant_poisson_binomial", "sum"),
              promoter=("significant_promoter", "sum"))
         .reset_index().sort_values("n_genes", ascending=False))
    y = np.arange(len(s))
    fig, ax = plt.subplots(figsize=(8.8, 0.52 * len(s) + 2.3))
    ax.barh(y + 0.19, s.shuffle, 0.36, color=BLUE, edgecolor=INK_MUTED,
            linewidth=0.5, label="vs dinucleotide-shuffled promoters")
    ax.barh(y - 0.19, s.promoter, 0.36, color=AQUA, edgecolor=INK_MUTED,
            linewidth=0.5, label="vs real background promoters")
    for yi, (_, r) in zip(y, s.iterrows()):
        ax.text(max(int(r.shuffle), int(r.promoter)) + 0.6, yi,
                f"{int(r.shuffle)} / {int(r.promoter)}", va="center",
                fontsize=8.2, color=INK_SECONDARY)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r.set_id}\n(n={int(r.n_genes)})" for _, r in s.iterrows()],
                       fontsize=8.4)
    ax.set_xlabel("motifs surviving BH < 0.05 (of 769 tested)")
    ax.set_xlim(0, max(float(s.shuffle.max()), 1) * 1.35 + 2)
    ax.set_title("S9f. Motifs surviving correction, by gene set and background\n"
                 "Every motif significant against shuffled DNA in the two larger "
                 "sets disappears against real promoters.",
                 fontsize=10.5, loc="left")
    ax.legend(frameon=False, fontsize=8.4, loc="lower right")
    save(fig, "Fig_S9f_significance_by_background.png",
         "motif_enrichment_results.tsv")

# -------------------------------------------------------------------- S9c ---
# Threshold sensitivity.
sens = load("motif_sensitivity_summary.tsv")
if sens is not None and len(sens):
    thr = sens[sens.variant.eq("threshold")]
    if len(thr):
        fig, ax = plt.subplots(figsize=(7.6, 4.0))
        for sid, d in thr.groupby("set_id"):
            d = d.sort_values("value")
            ax.plot(d.value.astype(float), d.pct_database_per_gene, marker="o",
                    label=sid, lw=1.6)
        ax.axvline(0.85, color=RED, ls="--", lw=1.1)
        ax.text(0.853, ax.get_ylim()[1] * 0.92, "the original's threshold",
                fontsize=7.6, color=RED)
        ax.set_xlabel("score threshold (fraction of each motif's maximum PWM score)")
        ax.set_ylabel("% of the 769-motif database\nmatching, per promoter")
        ax.set_title("S9c. The threshold, not the biology, sets how many motifs "
                     "are found\n", fontsize=10.5, loc="left")
        ax.legend(frameon=False, fontsize=8)
        save(fig, "Fig_S9c_threshold_sensitivity.png",
             "motif_sensitivity_summary.tsv")

# -------------------------------------------------------------------- S9d ---
# Is the factor even present in the tissue?
gtex = load("tf_gtex_expression.csv", sep=",")
if gtex is not None and len(gtex):
    d = gtex.sort_values("gtex_whole_blood_median_tpm")
    y = np.arange(len(d))
    tpm = d.gtex_whole_blood_median_tpm.astype(float).to_numpy()
    colours = [RED if v < 1 else AQUA for v in tpm]
    fig, ax = plt.subplots(figsize=(8.8, 0.62 * len(d) + 2.5))
    ax.barh(y, np.maximum(tpm, 0.01), color=colours, edgecolor=INK_MUTED,
            linewidth=0.5)
    ax.set_xscale("log")
    ax.axvline(1.0, color=INK_MUTED, ls="--", lw=1.0)
    for yi, (_, r) in zip(y, d.iterrows()):
        ax.text(max(float(r.gtex_whole_blood_median_tpm), 0.01) * 1.25, yi,
                f"{float(r.gtex_whole_blood_median_tpm):.2f} TPM   "
                f"(rank {int(r.gtex_whole_blood_rank_of_tissues)} of "
                f"{int(r.gtex_n_tissues)} tissues)",
                va="center", fontsize=8.4, color=INK_SECONDARY)
    ax.set_yticks(y)
    ax.set_yticklabels(d.tf, fontsize=10)
    ax.set_xlabel("GTEx v8 median expression in WHOLE BLOOD (TPM, log scale)")
    ax.set_xlim(0.008, 1e4)
    ax.set_title("S9d. Two of the four transcription factors the manuscript "
                 "names are absent from the tissue studied\n"
                 "NR1H4 (FXR) and PPARA rank last of 54 GTEx tissues in whole "
                 "blood. A motif for a factor that is not expressed cannot "
                 "support a regulatory claim there.",
                 fontsize=10.5, loc="left")
    save(fig, "Fig_S9d_tf_blood_expression.png", "tf_gtex_expression.csv")

# -------------------------------------------------------------------- S9e ---
# Motif redundancy among the factors the manuscript names.
red = load("motif_redundancy_clusters.tsv")
if red is not None and len(red):
    d = red.sort_values("n_models", ascending=False).head(14).iloc[::-1]
    y = np.arange(len(d))
    fig, ax = plt.subplots(figsize=(9.4, 0.44 * len(d) + 2.3))
    ax.barh(y, d.n_models, color=BLUE, edgecolor=INK_MUTED, linewidth=0.5,
            label="HOCOMOCO models in the cluster")
    ax.barh(y, d.n_distinct_tfs, color=ORANGE, edgecolor=INK_MUTED,
            linewidth=0.5, height=0.5, label="distinct transcription factors")
    for yi, (_, r) in zip(y, d.iterrows()):
        tfs = str(r.transcription_factors)
        ax.text(float(r.n_models) + 0.12, yi, tfs[:70], va="center",
                fontsize=7.4, color=INK_SECONDARY)
    ax.set_yticks(y)
    ax.set_yticklabels([f"cluster {int(c)}" for c in d.pwm_cluster], fontsize=8.4)
    ax.set_xlabel("count")
    ax.set_xlim(0, float(d.n_models.max()) * 2.6)
    ax.set_title("S9e. Motif models are not independent observations\n"
                 "Clusters of HOCOMOCO matrices at PWM correlation >= 0.80, "
                 "over the motifs that are significant anywhere plus the four "
                 "the manuscript names.", fontsize=10.5, loc="left")
    ax.legend(frameon=False, fontsize=8.4, loc="lower right")
    save(fig, "Fig_S9e_motif_redundancy.png", "motif_redundancy_clusters.tsv")

print("\nfigures complete")
