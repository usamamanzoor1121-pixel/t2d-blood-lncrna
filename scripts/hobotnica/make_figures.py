#!/usr/bin/env python3
"""
make_figures.py — publication-ready Stage 5 figures.

Uses the same validated colour palette and matplotlib conventions as the
project's existing 05_generate_figures.py, so the Stage 5 figures match the rest
of the manuscript's figure set.

Every panel is drawn from a committed Stage 5 CSV; nothing is recomputed here, so
a figure cannot disagree with the table it came from. Inputs that do not exist
yet are skipped with a message rather than fabricated.

Outputs: results/revised/hobotnica/figures/*.png
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

IN = Path("results/revised/hobotnica")
FIG = IN / "figures"

# GSE185011 is PBMC, not whole blood (docs/decision_reports/
# gse185011_pbmc_tissue_mismatch.md). It is excluded from the whole-blood
# primary analysis and shown only as a separately labelled sensitivity panel.
# Any figure that puts it in a grid beside whole-blood cohorts MUST say so on
# the panel itself, or a reader scanning the figure will take it for whole
# blood -- which is exactly the silent combination the decision forbids.
PBMC_COHORTS = {"GSE185011"}


def panel_label(acc: str) -> str:
    return f"{acc} [PBMC]" if acc in PBMC_COHORTS else acc

# Palette carried over from 05_generate_figures.py (validated, colourblind-safe)
BLUE, ORANGE, AQUA, RED = "#2a78d6", "#eb6834", "#1baf7a", "#e34948"
SURFACE = "#fcfcfb"
INK_PRIMARY, INK_SECONDARY, INK_MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, BASELINE = "#e1e0d9", "#c3c2b7"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Segoe UI", "DejaVu Sans", "Arial"],
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "axes.edgecolor": BASELINE, "axes.labelcolor": INK_SECONDARY,
    "text.color": INK_PRIMARY, "xtick.color": INK_MUTED, "ytick.color": INK_MUTED,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.axisbelow": True, "savefig.dpi": 200,
})

METHOD_COLOUR = {"DESeq2": BLUE, "edgeR": ORANGE, "limma_voom": AQUA,
                 "limma_trend": AQUA, "welch_t": RED}
CHANCE_H = 0.501   # established empirically in tests/test_hobotnica_reference.R


def _loglen_axis(ax):
    """Log x-axis showing only the four signature lengths.

    Matplotlib's log locator adds its own minor tick labels, which overprint the
    explicit majors and render as unreadable strings like "506 x 10^1".
    """
    ax.set_xscale("log")
    ax.set_xticks([50, 100, 200, 500])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())


def _save(fig, name, tight=True):
    FIG.mkdir(parents=True, exist_ok=True)
    p = FIG / name
    if tight:
        fig.tight_layout()
    fig.savefig(p, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {p}")


def fig_null_means():
    """Global case/control structure per cohort, against a no-structure baseline.

    The null is built from RANDOM gene sets scored against the TRUE labels, so
    its mean says how well an arbitrary gene set separates that cohort's cases
    from its controls.

    The raw mean is NOT plotted against a fixed chance line, because the
    H-score's expectation under no structure depends on the group sizes: a 20/10
    split on pure noise returns ~0.51, and GSE153315's observed 0.466 would
    otherwise read, meaninglessly, as "below chance". Each cohort is therefore
    shown against its own measured no-structure baseline (same group sizes, same
    pipeline, pure-noise matrix), and the diagnostic is the gap between them.
    """
    f = IN / "hscore_nulls_summary.csv"
    if not f.exists():
        print("skip fig_null_means: no hscore_nulls_summary.csv")
        return
    d = pd.read_csv(f)
    d = d[d.signature_length.isin([50, 100, 200, 500])]
    obs = d.groupby("cohort").null_mean.mean()

    bf = IN / "null_baseline_by_group_size.csv"
    base = None
    if bf.exists():
        b = pd.read_csv(bf)
        b = b[b.signature_length.isin([50, 100, 200, 500])]
        base = b.groupby("cohort").baseline_mean.mean()
        sizes = b.groupby("cohort")[["n_case", "n_ctrl"]].first()
    t = pd.DataFrame({"observed": obs})
    if base is not None:
        t["baseline"] = base
        t["excess"] = t.observed - t.baseline
        t = t.sort_values("excess")
    else:
        t = t.sort_values("observed")

    fig, ax = plt.subplots(figsize=(9.5, 5))
    y = np.arange(len(t))
    if base is not None:
        for yi, (idx, r) in enumerate(t.iterrows()):
            ax.plot([r.baseline, r.observed], [yi, yi], color=BASELINE, lw=3,
                    solid_capstyle="round", zorder=1)
        ax.scatter(t.baseline, y, s=46, color=INK_MUTED, zorder=3,
                   label="no-structure baseline (same group sizes)")
        ax.scatter(t.observed, y, s=62,
                   color=[RED if e > 0.02 else (BLUE if e < -0.02 else AQUA)
                          for e in t.excess],
                   zorder=4, label="observed random-gene-set null")
        for yi, (idx, r) in enumerate(t.iterrows()):
            ax.annotate(f"{r.excess:+.3f}", xy=(max(r.observed, r.baseline) + 0.008,
                                                yi),
                        va="center", fontsize=8.5, color=INK_SECONDARY)
        labels = [f"{panel_label(i)}  ({int(sizes.loc[i, 'n_case'])}/"
                  f"{int(sizes.loc[i, 'n_ctrl'])})" for i in t.index]
        ax.set_xlabel("Mean H-score of matched-length RANDOM gene sets")
        ax.set_title("Does an ARBITRARY gene set already separate this cohort's cases "
                     "from controls?\nGap from the no-structure baseline is the "
                     "diagnostic; the raw value is not, because chance depends on "
                     "group size",
                     fontsize=11, fontweight="bold", loc="left", pad=12)
        ax.legend(frameon=False, fontsize=9, loc="lower right")
    else:
        ax.barh(y, t.observed, color=BLUE, height=0.55)
        labels = [panel_label(i) for i in t.index]
        ax.set_xlabel("Mean H-score of matched-length random gene sets")
        ax.set_title("Random-gene-set null mean by cohort\n"
                     "(no-structure baseline not yet computed - raw values only)",
                     fontsize=11, fontweight="bold", loc="left", pad=12)
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=9.5)
    ax.grid(axis="y", visible=False)
    ax.spines[["top", "right", "left"]].set_visible(False)
    _save(fig, "Fig_S5a_global_structure_vs_baseline.png")


def fig_inm_sample_hscores():
    """In-sample H by cohort and method, against the matched null band."""
    f = IN / "hscores.csv"
    if not f.exists():
        print("skip fig_in_sample: no hscores.csv")
        return
    d = pd.read_csv(f)
    d = d[(d.model == "unadj") & d.signature.str.startswith("top")]
    d["N"] = d.signature_length
    cohorts = sorted(d.cohort.unique())
    ncol = 4
    nrow = int(np.ceil(len(cohorts) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.0 * ncol, 3.1 * nrow),
                             sharey=True)
    axes = np.atleast_1d(axes).ravel()
    for ax, acc in zip(axes, cohorts):
        sub = d[d.cohort == acc]
        for m, g in sub.groupby("method"):
            g = g.sort_values("N")
            ax.plot(g.N, g.h_score, "o-", ms=4.5, lw=1.5,
                    color=METHOD_COLOUR.get(m, INK_MUTED), label=m)
        nl = sub.groupby("N")[["null_random_mean", "null_random_sd"]].mean()
        if not nl.empty:
            ax.fill_between(nl.index,
                            nl.null_random_mean - 2 * nl.null_random_sd,
                            nl.null_random_mean + 2 * nl.null_random_sd,
                            color=BASELINE, alpha=0.45, lw=0,
                            label="random null ±2 SD")
            ax.plot(nl.index, nl.null_random_mean, color=INK_MUTED, lw=1.2, ls="--")
        ax.axhline(CHANCE_H, color=INK_PRIMARY, lw=0.9, ls=":")
        _loglen_axis(ax)
        n = sub[["n_case", "n_ctrl"]].iloc[0] if len(sub) else (0, 0)
        ax.set_title(f"{panel_label(acc)}  ({int(n.iloc[0])}/{int(n.iloc[1])})",
                     fontsize=10, fontweight="bold", loc="left")
        ax.set_xlabel("Signature length")
    for ax in axes[len(cohorts):]:
        ax.set_visible(False)
    axes[0].set_ylabel("H-score (in-sample)")
    axes[0].set_ylim(0.4, 1.03)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=9, ncol=5,
               loc="lower center", bbox_to_anchor=(0.5, 0.0))
    # hspace matters here: without it a second row's panel titles collide with
    # the first row's x-axis labels.
    fig.subplots_adjust(bottom=0.20 if nrow > 1 else 0.26,
                        top=0.86 if nrow > 1 else 0.80, hspace=0.55)
    fig.suptitle("In-sample H-scores are near-ceiling and must NOT be read as validation:\n"
                 "the genes were selected on the same samples the score is computed from",
                 fontsize=11.5, fontweight="bold", x=0.01, ha="left")
    _save(fig, "Fig_S5b_in_sample_hscores.png", tight=False)


def fig_transfer():
    """In-sample vs transferred H — the decisive comparison."""
    f = IN / "cross_cohort_transfer.csv"
    if not f.exists():
        print("skip fig_transfer: no cross_cohort_transfer.csv")
        return
    d = pd.read_csv(f)
    d = d[(d.model == "unadj") & (d.target_tissue == "whole_blood") & d.h_score.notna()]
    ins = d[d.same_cohort]
    out = d[~d.same_cohort]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5),
                                   gridspec_kw={"width_ratios": [1, 1.4]})
    bins = np.linspace(0.35, 1.0, 40)
    ax1.hist(ins.h_score, bins=bins, color=ORANGE, alpha=0.8,
             label=f"in-sample (n={len(ins)})")
    ax1.hist(out.h_score, bins=bins, color=BLUE, alpha=0.8,
             label=f"transferred to another cohort (n={len(out)})")
    ax1.hist(out.null_mean, bins=bins, color=BASELINE, alpha=0.75,
             label="matched random null (mean)")
    ax1.axvline(CHANCE_H, color=INK_PRIMARY, lw=1.2, ls="--")
    ax1.set_xlabel("H-score"); ax1.set_ylabel("Signatures")
    ax1.set_title("Signatures stop separating once moved\nto an independent cohort",
                  fontsize=11, fontweight="bold", loc="left")
    ax1.legend(frameon=False, fontsize=8.5)
    ax1.spines[["top", "right"]].set_visible(False)

    # The heatmap shows H MINUS that target's own matched random-gene-set null,
    # not raw H. Raw H is not comparable across targets: a 5-vs-5 cohort scores
    # ~0.73 for an ARBITRARY gene set (Fig_S5a), so a raw-H heatmap puts a solid
    # red column under such a target and invites the reader to see transfer
    # where there is only a group-size baseline. The difference is centred at 0
    # and is the quantity the significance tests actually use. Raw H and the
    # null means are both retained in cross_cohort_transfer.csv and T9/T10.
    out = out.copy()
    out["h_minus_null"] = out.h_score - out.null_mean
    piv = out.pivot_table(index="source_cohort", columns="target_cohort",
                          values="h_minus_null", aggfunc="mean")
    nullmean = out.groupby("target_cohort").null_mean.mean()
    lim = float(np.nanmax(np.abs(piv.values))) if piv.size else 0.1
    lim = max(lim, 0.02)
    im = ax2.imshow(piv.values, cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
    ax2.set_xticks(range(len(piv.columns)))
    xlabels = [panel_label(c) + "\n" + f"null {nullmean.get(c, np.nan):.2f}"
               for c in piv.columns]
    ax2.set_xticklabels(xlabels, rotation=45, ha="right", fontsize=8)
    ax2.set_yticks(range(len(piv.index)))
    ax2.set_yticklabels([panel_label(i) for i in piv.index], fontsize=8.5)
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            v = piv.values[i, j]
            if np.isfinite(v):
                ax2.text(j, i, f"{v:+.3f}", ha="center", va="center", fontsize=7.5,
                         color="white" if abs(v) > 0.55 * lim else INK_PRIMARY)
    ax2.set_xlabel("Evaluated in (target cohort)")
    ax2.set_ylabel("Signature derived in (source)")
    ax2.set_title("Transferred H-score MINUS that target's own matched random null"
                  "\n(0 = indistinguishable from an arbitrary gene set of the "
                  "same length)",
                  fontsize=11, fontweight="bold", loc="left")
    ax2.grid(False)
    cb = fig.colorbar(im, ax=ax2, shrink=0.8, pad=0.02)
    cb.set_label("H - matched null", fontsize=9, color=INK_SECONDARY)
    cb.outline.set_visible(False)
    _save(fig, "Fig_S5c_cross_cohort_transfer.png")


def fig_nested_cv():
    """Held-out H-scores per fold — the leak-free performance estimate."""
    f = IN / "nested_cv.csv"
    if not f.exists():
        print("skip fig_nested_cv: no nested_cv.csv")
        return
    d = pd.read_csv(f)
    if d.empty:
        print("skip fig_nested_cv: empty")
        return
    cohorts = sorted(d.cohort.unique())
    fig, axes = plt.subplots(1, len(cohorts), figsize=(4.3 * len(cohorts), 4.2),
                             sharey=True, squeeze=False)
    axes = axes.ravel()
    for ax, acc in zip(axes, cohorts):
        sub = d[d.cohort == acc]
        methods = sorted(sub.method.unique())
        for i, m in enumerate(methods):
            g = sub[sub.method == m]
            xs = g.signature_length + (i - len(methods) / 2) * 6
            ax.scatter(xs, g.h_heldout, s=26, alpha=0.85,
                       color=METHOD_COLOUR.get(m, INK_MUTED), label=m, zorder=3)
            agg = g.groupby("signature_length").h_heldout.mean()
            ax.plot(agg.index, agg.values, lw=1.4,
                    color=METHOD_COLOUR.get(m, INK_MUTED), zorder=2)
        nl = sub.groupby("signature_length")[["null_mean", "null_sd"]].mean()
        ax.fill_between(nl.index, nl.null_mean - 2 * nl.null_sd,
                        nl.null_mean + 2 * nl.null_sd,
                        color=BASELINE, alpha=0.45, lw=0, label="random null ±2 SD")
        ax.axhline(CHANCE_H, color=INK_PRIMARY, lw=0.9, ls=":")
        _loglen_axis(ax)
        ax.set_xlabel("Signature length")
        ax.set_title(panel_label(acc), fontsize=10.5, fontweight="bold",
                     loc="left")
    axes[0].set_ylabel("H-score on held-out samples")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=9, ncol=5, loc="lower center",
               bbox_to_anchor=(0.5, 0.0))
    fig.subplots_adjust(bottom=0.24, top=0.80)
    fig.suptitle("Nested cross-validation: signature derived on training folds, "
                 "scored on held-out samples\n(each point is one fold)",
                 fontsize=11.5, fontweight="bold", x=0.01, ha="left")
    _save(fig, "Fig_S5d_nested_cv_heldout.png", tight=False)


def fig_biotype():
    """Coding vs non-coding composition of the evaluated signatures."""
    f = IN / "hscores.csv"
    if not f.exists():
        return
    d = pd.read_csv(f)
    d = d[(d.model == "unadj") & d.signature.str.startswith("top")]
    cols = ["n_protein_coding", "n_lncRNA", "n_pseudogene",
            "n_other_biotype", "n_unannotated"]
    frac = d.groupby("cohort")[cols].sum()
    frac = frac.div(frac.sum(axis=1), axis=0) * 100
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    bottom = np.zeros(len(frac))
    colours = [BLUE, ORANGE, AQUA, BASELINE, INK_MUTED]
    labels = ["protein-coding", "lncRNA", "pseudogene", "other biotype",
              "unannotated"]
    for c, col, lab in zip(cols, colours, labels):
        ax.bar(frac.index, frac[c], bottom=bottom, color=col, label=lab, width=0.68)
        bottom += frac[c].values
    ax.set_ylabel("% of signature genes")
    ax.set_ylim(0, 100)
    ax.set_xticks(range(len(frac.index)))
    ax.set_xticklabels([panel_label(i) for i in frac.index],
                       rotation=45, ha="right", fontsize=9)
    ax.set_title("Biotype composition of the evaluated signatures\n"
                 "(pooled over methods and lengths, unadjusted model)",
                 fontsize=11.5, fontweight="bold", loc="left", pad=12)
    ax.grid(axis="x", visible=False)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=9, ncol=5, loc="upper center",
              bbox_to_anchor=(0.5, -0.22))
    _save(fig, "Fig_S5e_signature_biotype_composition.png")


if __name__ == "__main__":
    fig_null_means()
    fig_inm_sample_hscores()
    fig_transfer()
    fig_nested_cv()
    fig_biotype()
    print("done")
