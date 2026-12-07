#!/usr/bin/env python3
"""
make_figures_stage8.py — Stage 8 figures.

Each figure names its source table in its own caption line, so any plotted
value traces back to the CSV that produced it. A figure whose input is missing
is skipped with a printed reason rather than drawn from partial data.

THE RULE FROM docs/stage8_design.md §8, enforced here: a dot plot is drawn only
for a family that actually has a term surviving correction. Where nothing
survives, the honest picture is the p-value calibration, so that is what is
drawn instead. No enrichment network or gene-concept plot is built out of
non-significant terms, and no figure is drawn that would look like a finding
where there is none.

Usage:  python3 scripts/enrichment/make_figures_stage8.py
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

IN = Path("results/revised/stage8")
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
DB_COLOUR = {"GO:BP": BLUE, "GO:CC": ORANGE, "GO:MF": AQUA,
             "KEGG": "#8a6fd4", "Reactome": RED}
ALPHA = 0.05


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


def wrap(s, n=46):
    out, line = [], ""
    for w in str(s).split():
        if len(line) + len(w) + 1 > n:
            out.append(line)
            line = w
        else:
            line = f"{line} {w}".strip()
    out.append(line)
    return "\n".join(out)


tested = load("enrichment_all_results.csv.gz")
acct = load("enrichment_accounting.csv")

# -------------------------------------------------------------------- S8a ---
# Dot plot: every S1 x B1 term surviving correction, with its diagnostics.
if tested is not None:
    p = tested[tested.gene_set.eq("S1") & tested.background.eq("B1")
               & tested.significant.eq(True)].copy()
    if len(p):
        p = p.sort_values(["database", "p_adj_BH"])
        p["label"] = [wrap(t) for t in p.term_name]
        y = np.arange(len(p))[::-1]
        fig, ax = plt.subplots(figsize=(10.4, 0.46 * len(p) + 2.1))
        ax.scatter(p.enrichment_ratio, y,
                   s=np.clip(p.n_input_genes * 34, 40, 420),
                   c=[DB_COLOUR.get(d, BASELINE) for d in p.database],
                   edgecolor=INK_MUTED, linewidth=0.6, zorder=3)
        for yi, (_, r) in zip(y, p.iterrows()):
            flags = []
            if r.single_gene_driven is True or str(r.single_gene_driven) == "True":
                flags.append("1-gene")
            if r.single_family_driven is True or str(r.single_family_driven) == "True":
                flags.append("1-family")
            if str(r.get("significant_without_pcb_overlap")) == "False":
                flags.append("lost w/o CAMP+MMP8")
            txt = f"  BH {r.p_adj_BH:.1e}  n={int(r.n_input_genes)}"
            if flags:
                txt += "   [" + ", ".join(flags) + "]"
            ax.text(r.enrichment_ratio, yi, txt, va="center", fontsize=7.1,
                    color=INK_SECONDARY)
        ax.set_yticks(y)
        ax.set_yticklabels(p.label, fontsize=7.6)
        ax.set_xlabel("enrichment ratio  (k/n) / (K/N)")
        ax.set_xlim(0, float(p.enrichment_ratio.max()) * 1.65)
        ax.set_title("S8a. The 60-gene stability-filtered set: every term "
                     f"surviving BH < {ALPHA}\n"
                     "primary background B1 (13,220 eligible protein-coding "
                     "genes). Bracketed flags mark terms that fail a diagnostic.",
                     fontsize=10.5, loc="left")
        handles = [plt.Line2D([], [], marker="o", ls="", color=c, label=d,
                              markeredgecolor=INK_MUTED, markersize=8)
                   for d, c in DB_COLOUR.items() if d in set(p.database)]
        ax.legend(handles=handles, loc="lower right", frameon=False, fontsize=8)
        save(fig, "Fig_S8a_primary_enrichment_dotplot.png",
             "table_03..07 / enrichment_all_results.csv.gz")
    else:
        print("skip S8a: no S1 x B1 term survived correction")

# -------------------------------------------------------------------- S8b ---
# p-value calibration for every primary family, including those with 0 hits.
if tested is not None:
    p = tested[tested.gene_set.eq("S1") & tested.background.eq("B1")]
    dbs = [d for d in DB_COLOUR if (p.database == d).any()]
    if dbs:
        fig, axes = plt.subplots(1, len(dbs), figsize=(2.9 * len(dbs), 3.3),
                                 sharey=True)
        axes = np.atleast_1d(axes)
        for ax, db in zip(axes, dbs):
            d = p[p.database.eq(db)].sort_values("p_raw")
            obs = -np.log10(np.clip(d.p_raw.to_numpy(), 1e-300, 1))
            n = len(obs)
            exp = -np.log10((np.arange(1, n + 1) - 0.5) / n)
            lim = max(obs.max() if n else 1, exp.max() if n else 1) * 1.08
            ax.plot([0, lim], [0, lim], color=BASELINE, lw=1.2, zorder=1)
            nsig = int(d.significant.sum())
            ax.scatter(exp, obs, s=15, c=DB_COLOUR[db], alpha=0.85,
                       edgecolor="none", zorder=3)
            ax.set_title(f"{db}\n{n} tested, {nsig} at BH<{ALPHA}", fontsize=9)
            ax.set_xlabel("expected $-\\log_{10}p$")
            ax.set_xlim(0, lim)
            ax.set_ylim(0, lim)
        axes[0].set_ylabel("observed $-\\log_{10}p$")
        fig.suptitle("S8b. p-value calibration per testing family, S1 x B1 — "
                     "the honest picture where nothing survives (GO:MF, KEGG)",
                     fontsize=10.5, x=0.01, ha="left")
        save(fig, "Fig_S8b_pvalue_calibration.png",
             "enrichment_all_results.csv.gz")

# -------------------------------------------------------------------- S8c ---
# Background sensitivity: the same gene set against four backgrounds.
if acct is not None:
    a = acct[acct.gene_set.eq("S1")]
    if len(a):
        order = ["B1", "B2", "B3:welch_t", "B4"]
        order = [b for b in order if (a.background == b).any()]
        dbs = [d for d in DB_COLOUR if (a.database == d).any()]
        x = np.arange(len(dbs))
        w = 0.8 / max(len(order), 1)
        fig, ax = plt.subplots(figsize=(8.6, 4.0))
        shades = {"B1": BLUE, "B2": AQUA, "B3:welch_t": BASELINE, "B4": RED}
        for i, bg in enumerate(order):
            vals = [int(a[(a.database == d) & (a.background == bg)]
                        .n_significant.sum()) for d in dbs]
            size = int(a[a.background == bg].background_genes_total.iloc[0])
            bars = ax.bar(x + i * w - 0.4 + w / 2, vals, w,
                          label=f"{bg}  (N={size:,})",
                          color=shades.get(bg, BASELINE),
                          edgecolor=INK_MUTED, linewidth=0.5)
            ax.bar_label(bars, fontsize=7.5, color=INK_SECONDARY, padding=1)
        ax.set_xticks(x)
        ax.set_xticklabels(dbs)
        ax.set_ylabel(f"terms at BH < {ALPHA}")
        ax.set_title("S8c. Background choice is not cosmetic: the same 60 genes "
                     "against four backgrounds\nB1/B2/B3 are the defensible "
                     "universes; B4 (all GENCODE protein-coding) is the wrong "
                     "one, shown to quantify the distortion.",
                     fontsize=10.5, loc="left")
        ax.legend(frameon=False, fontsize=8.4)
        save(fig, "Fig_S8c_background_sensitivity.png",
             "enrichment_accounting.csv / table_08_sensitivity_comparison.csv")

# -------------------------------------------------------------------- S8d ---
# Gene-concept matrix for the one multi-gene, multi-family cluster.
if tested is not None:
    p = tested[tested.gene_set.eq("S1") & tested.background.eq("B1")
               & tested.significant.eq(True)].copy()
    gran = p[~p.single_family_driven.astype(str).eq("True")
             & ~p.single_gene_driven.astype(str).eq("True")]
    if len(gran):
        genes = sorted({g for s in gran.input_genes for g in str(s).split(";")})
        terms = list(gran.sort_values("p_adj_BH").term_name)
        M = np.zeros((len(terms), len(genes)))
        for i, (_, r) in enumerate(gran.sort_values("p_adj_BH").iterrows()):
            for g in str(r.input_genes).split(";"):
                M[i, genes.index(g)] = 1
        fig, ax = plt.subplots(figsize=(0.62 * len(genes) + 4.2,
                                        0.42 * len(terms) + 2.6))
        ax.imshow(M, cmap="Blues", vmin=0, vmax=1.6, aspect="auto")
        ax.set_xticks(range(len(genes)))
        ax.set_xticklabels(genes, rotation=45, ha="right", fontsize=8.6)
        ax.set_yticks(range(len(terms)))
        ax.set_yticklabels([wrap(t, 34) for t in terms], fontsize=8)
        ax.set_xticks(np.arange(-0.5, len(genes), 1), minor=True)
        ax.set_yticks(np.arange(-0.5, len(terms), 1), minor=True)
        ax.grid(which="minor", color=SURFACE, lw=1.4)
        ax.grid(which="major", visible=False)
        # Mark the two genes shared with the Stage 7 PC-B positive control.
        for g in ("CAMP", "MMP8"):
            if g in genes:
                ax.get_xticklabels()[genes.index(g)].set_color(RED)
        n_keep = int(gran.get("significant_without_pcb_overlap",
                              pd.Series(dtype=object)).astype(str).eq("True").sum())
        ax.set_title("S8d. The one enrichment cluster that passes both "
                     "diagnostics: neutrophil / secretory granule\n"
                     "Genes in red (CAMP, MMP8) are the two this set shares with "
                     "the Stage 7 PC-B control. Removing them leaves "
                     f"{n_keep} of {len(gran)} of these terms below BH {ALPHA} "
                     "(specific granule lumen, at 0.049).",
                     fontsize=10.5, loc="left")
        save(fig, "Fig_S8d_granule_gene_concept.png",
             "enrichment_all_results.csv.gz / table_08e_leave_pcb_overlap_out.csv")
    else:
        print("skip S8d: no term passed both the gene and family diagnostics")

# -------------------------------------------------------------------- S8e ---
# Term redundancy: why a count of terms is not a count of findings.
red = load("table_08c_term_redundancy.csv")
if red is not None and len(red):
    r = red.sort_values("n_significant_terms", ascending=False).head(12).iloc[::-1]
    lbl = [f"{a} · {b} · {c}" for a, b, c in
           zip(r.gene_set, r.database, r.background)]
    y = np.arange(len(r))
    fig, ax = plt.subplots(figsize=(9.6, 0.42 * len(r) + 2.2))
    ax.barh(y, r.n_significant_terms, color=BASELINE, edgecolor=INK_MUTED,
            linewidth=0.5, label="significant terms")
    ax.barh(y, r.n_redundancy_clusters, color=BLUE, edgecolor=INK_MUTED,
            linewidth=0.5, height=0.52, label="distinct redundancy clusters")
    for yi, (_, rr) in zip(y, r.iterrows()):
        ax.text(rr.n_significant_terms + 1.4, yi,
                f"{int(rr.n_distinct_input_genes_involved)} genes; "
                f"largest cluster {int(rr.largest_cluster_n_terms)} terms",
                va="center", fontsize=7.4, color=INK_SECONDARY)
    ax.set_yticks(y)
    ax.set_yticklabels(lbl, fontsize=8)
    ax.set_xlabel(f"number of terms at BH < {ALPHA}")
    ax.set_xlim(0, float(r.n_significant_terms.max()) * 1.5)
    ax.set_title("S8e. A count of terms is not a count of findings\n"
                 "S2's 136 significant Reactome pathways collapse to 22 "
                 "clusters: 112 of them carry the identical seven "
                 "replication-dependent histone genes.", fontsize=10.5,
                 loc="left")
    ax.legend(frameon=False, fontsize=8.4, loc="lower right")
    save(fig, "Fig_S8e_term_redundancy.png", "table_08c_term_redundancy.csv")

# -------------------------------------------------------------------- S8f ---
# lncRNA candidates: what is actually known about each locus.
lnc = load("table_09_lncrna_annotation.csv")
if lnc is not None and len(lnc):
    d = lnc.copy()
    d["tpm"] = pd.to_numeric(
        d.tissue_expression_evidence.astype(str).str.extract(
            r"median\s+([0-9.]+)\s+TPM")[0], errors="coerce")
    d = d.iloc[::-1]
    y = np.arange(len(d))
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(12.4, 0.5 * len(d) + 2.4),
        gridspec_kw={"width_ratios": [1.15, 1]}, sharey=True)

    cls_colour = {"moderately stable": BLUE, "cohort-dependent": ORANGE,
                  "inconclusive": BASELINE, "not evaluated": "#f0eeea"}
    ax1.barh(y, d.measured_n_whole_blood_cohorts,
             color=[cls_colour.get(c, BASELINE) for c in d.stage7_stability_class],
             edgecolor=INK_MUTED, linewidth=0.5)
    ax1.axvline(6, color=RED, ls="--", lw=1.1)
    ax1.text(6.12, -0.9, "concordance rules\nunderpowered below 6",
             fontsize=7, color=RED, va="bottom")
    ax1.set_yticks(y)
    # ZBED3 is protein-coding; it is here only because the manuscript carried
    # it alongside the non-coding candidates. Label it for what it is.
    ax1.set_yticklabels(
        [f"{c}\n(protein-coding)" if c == "ZBED3" else c for c in d.candidate],
        fontsize=9)
    ax1.set_xlabel("whole-blood cohorts measuring the gene (of 7)")
    ax1.set_xlim(0, 7.8)
    for yi, (_, r) in zip(y, d.iterrows()):
        ax1.text(0.12, yi, f"{r.stage7_stability_class}", fontsize=7,
                 color=INK_SECONDARY, va="center")

    ax2.barh(y, d.tpm.fillna(0), color=AQUA, edgecolor=INK_MUTED, linewidth=0.5)
    ax2.set_xscale("symlog", linthresh=0.05)
    ax2.set_xlabel("GTEx v8 whole-blood median TPM")
    for yi, (_, r) in zip(y, d.iterrows()):
        rel = str(r.relationship).split(" (")[0]
        near = r.nearest_protein_coding_gene
        dist = ("" if pd.isna(r.distance_bp)
                else f", {int(r.distance_bp):,} bp" if r.distance_bp else ", overlapping")
        ax2.text(float(d.tpm.max() or 1) * 1.5, yi,
                 f"{rel} — nearest {near}{dist}", fontsize=7.2,
                 color=INK_SECONDARY, va="center")
    ax2.set_xlim(0, float(d.tpm.max() or 1) * 14)

    handles = [plt.Line2D([], [], marker="s", ls="", color=c, label=k,
                          markeredgecolor=INK_MUTED, markersize=9)
               for k, c in cls_colour.items()]
    ax1.legend(handles=handles, frameon=False, fontsize=8,
               loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=4,
               title="Stage 7 leave-one-out class", title_fontsize=8)
    fig.suptitle("S8f. The non-coding candidates: measurability, external "
                 "expression, and locus context\n"
                 "Genomic relationship is a coordinate fact. It is not evidence "
                 "of regulation, and none of these is a biomarker.",
                 fontsize=10.5, x=0.01, ha="left")
    save(fig, "Fig_S8f_lncrna_candidate_annotation.png",
         "table_09_lncrna_annotation.csv / external_gtex_expression.csv")

print("\nfigures complete")
