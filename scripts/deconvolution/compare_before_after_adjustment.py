#!/usr/bin/env python3
"""
compare_before_after_adjustment.py
==================================
Compares differential expression before and after cell-composition adjustment,
separately for coding and non-coding genes.

This is Phase 2.4 of the review: "Compare candidates before/after adjustment, by
biotype. Report coding and non-coding candidates separately. If a candidate
disappears, state that it likely reflects a population shift rather than
T2D-specific expression."

The comparison is like-for-like by construction: run_de_methods.R always derives
its gene filter from the unadjusted design, so the adjusted and unadjusted runs
for a cohort test an identical gene set (an earlier version filtered against the
adjusted design and produced 22,677 vs 18,437 genes for GSE153315, which would
have made every "gained/lost" count partly an artefact of the filter).

Biotypes come from the Stage 3 symbol annotation, which flags symbols whose
GENCODE v44 records disagree instead of silently picking one.

Inputs : results/revised/differential_expression/<COHORT>__<method>__{unadj,adj-*}.csv.gz
         results/revised/annotation/symbol_annotation_v44.csv.gz
Outputs: results/revised/deconvolution/before_after_adjustment_summary.csv
         results/revised/deconvolution/before_after_adjustment_by_biotype.csv
         results/revised/deconvolution/before_after_named_candidates.csv
         results/revised/deconvolution/before_after_adjustment_report.txt
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

DE = Path("results/revised/differential_expression")
ANN = Path("results/revised/annotation/symbol_annotation_v44.csv.gz")
OUT = Path("results/revised/deconvolution")
ALPHA = 0.05

# The six candidates the original manuscript names in its Abstract/Discussion/
# Conclusions, plus the two genes that actually ranked 1st and 2nd in its own
# Table 2 (see docs/stage3_annotation_report.md Part B.4).
NAMED_CANDIDATES = ["EPHA2", "TPCN1", "ZBED3", "GABPB1-AS1", "SIGLEC17P",
                    "LINC02044", "ENSG00000261799", "H2AFY", "MACROH2A1",
                    "LAS1L", "TM9SF4"]

PAT = re.compile(r"^(?P<cohort>GSE\d+)__(?P<method>.+?)__(?P<tag>unadj|adj-.+)\.csv\.gz$")


def discover() -> pd.DataFrame:
    rows = []
    for p in sorted(DE.glob("GSE*__*.csv.gz")):
        m = PAT.match(p.name)
        if m:
            rows.append({**m.groupdict(), "path": p})
    return pd.DataFrame(rows)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    files = discover()
    if files.empty:
        raise SystemExit(f"no DE result files found under {DE}")

    ann = pd.read_csv(ANN)[["gene_symbol", "coarse_class", "sub_biotype",
                            "biotype_ambiguous"]]
    ann = ann.rename(columns={"gene_symbol": "gene"})

    lines: list[str] = []

    def emit(s=""):
        print(s)
        lines.append(s)

    adj_tags = sorted(t for t in files["tag"].unique() if t.startswith("adj-"))
    if not adj_tags:
        raise SystemExit("no adjusted runs found — nothing to compare")
    emit("=" * 104)
    emit("DIFFERENTIAL EXPRESSION BEFORE vs AFTER CELL-COMPOSITION ADJUSTMENT")
    emit("=" * 104)
    emit(f"adjusted model(s) found: {adj_tags}")
    emit("")

    summary_rows, biotype_rows, cand_rows = [], [], []

    for tag in adj_tags:
        pairs = (files[files.tag == tag][["cohort", "method", "path"]]
                 .merge(files[files.tag == "unadj"][["cohort", "method", "path"]],
                        on=["cohort", "method"], suffixes=("_adj", "_unadj")))
        for r in pairs.itertuples(index=False):
            a = pd.read_csv(r.path_unadj)[["gene", "log2FC", "pvalue", "padj"]]
            b = pd.read_csv(r.path_adj)[["gene", "log2FC", "pvalue", "padj"]]
            j = a.merge(b, on="gene", suffixes=("_unadj", "_adj"))
            if j.empty:
                continue
            same_universe = (len(a) == len(b) == len(j))

            sig_u = set(j.loc[j.padj_unadj < ALPHA, "gene"])
            sig_a = set(j.loc[j.padj_adj < ALPHA, "gene"])
            retained, lost, gained = sig_u & sig_a, sig_u - sig_a, sig_a - sig_u

            summary_rows.append({
                "cohort": r.cohort, "method": r.method, "adjusted_model": tag,
                "identical_gene_universe": same_universe,
                "n_genes_compared": len(j),
                "n_sig_unadjusted": len(sig_u),
                "n_sig_adjusted": len(sig_a),
                "n_retained": len(retained),
                "n_lost_after_adjustment": len(lost),
                "n_gained_after_adjustment": len(gained),
                "pct_lost": (100 * len(lost) / len(sig_u)) if sig_u else np.nan,
                "spearman_log2FC": j.log2FC_unadj.corr(j.log2FC_adj, method="spearman"),
                "spearman_neglog10p": pd.Series(
                    -np.log10(j.pvalue_unadj.clip(lower=1e-300))).corr(
                    pd.Series(-np.log10(j.pvalue_adj.clip(lower=1e-300))),
                    method="spearman"),
                "median_abs_log2FC_unadj": j.log2FC_unadj.abs().median(),
                "median_abs_log2FC_adj": j.log2FC_adj.abs().median(),
            })

            # --- by biotype ---------------------------------------------------
            jb = j.merge(ann, on="gene", how="left")
            jb["coarse_class"] = jb["coarse_class"].fillna("unannotated")
            for cls, g in jb.groupby("coarse_class"):
                su = set(g.loc[g.padj_unadj < ALPHA, "gene"])
                sa = set(g.loc[g.padj_adj < ALPHA, "gene"])
                biotype_rows.append({
                    "cohort": r.cohort, "method": r.method, "adjusted_model": tag,
                    "coarse_class": cls, "n_genes": len(g),
                    "n_sig_unadjusted": len(su), "n_sig_adjusted": len(sa),
                    "n_lost": len(su - sa), "n_gained": len(sa - su),
                    "pct_lost": (100 * len(su - sa) / len(su)) if su else np.nan,
                })

            # --- the manuscript's own named candidates ------------------------
            cj = jb[jb.gene.isin(NAMED_CANDIDATES)]
            for row in cj.itertuples(index=False):
                cand_rows.append({
                    "cohort": r.cohort, "method": r.method, "adjusted_model": tag,
                    "gene": row.gene, "coarse_class": row.coarse_class,
                    "sub_biotype": row.sub_biotype,
                    "log2FC_unadj": row.log2FC_unadj, "log2FC_adj": row.log2FC_adj,
                    "pvalue_unadj": row.pvalue_unadj, "pvalue_adj": row.pvalue_adj,
                    "padj_unadj": row.padj_unadj, "padj_adj": row.padj_adj,
                    "log2FC_shrunk_pct": (
                        100 * (1 - abs(row.log2FC_adj) / abs(row.log2FC_unadj))
                        if row.log2FC_unadj and abs(row.log2FC_unadj) > 1e-12 else np.nan),
                })

    summary = pd.DataFrame(summary_rows)
    biotype = pd.DataFrame(biotype_rows)
    cands = pd.DataFrame(cand_rows)

    summary.to_csv(OUT / "before_after_adjustment_summary.csv", index=False)
    biotype.to_csv(OUT / "before_after_adjustment_by_biotype.csv", index=False)
    cands.to_csv(OUT / "before_after_named_candidates.csv", index=False)

    pd.set_option("display.width", 230, "display.max_columns", 40)
    emit("PER COHORT x METHOD")
    emit("-" * 104)
    emit(summary[["cohort", "method", "identical_gene_universe", "n_genes_compared",
                  "n_sig_unadjusted", "n_sig_adjusted", "n_lost_after_adjustment",
                  "n_gained_after_adjustment", "pct_lost", "spearman_log2FC"]]
         .to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    if not summary.identical_gene_universe.all():
        emit("")
        emit("WARNING: at least one comparison does not have an identical gene universe;")
        emit("gained/lost counts for those rows are not purely an adjustment effect.")

    emit("")
    emit("BY BIOTYPE  (coding vs non-coding reported separately, per Phase 2.4)")
    emit("-" * 104)
    agg = (biotype.groupby(["coarse_class"])
           [["n_genes", "n_sig_unadjusted", "n_sig_adjusted", "n_lost", "n_gained"]]
           .sum().sort_values("n_sig_unadjusted", ascending=False))
    agg["pct_lost"] = 100 * agg.n_lost / agg.n_sig_unadjusted.replace(0, np.nan)
    emit(agg.to_string(float_format=lambda x: f"{x:.1f}"))

    emit("")
    emit("THE MANUSCRIPT'S OWN NAMED CANDIDATES, BEFORE vs AFTER")
    emit("-" * 104)
    if cands.empty:
        emit("(none of the named candidates appear in a cohort where adjustment was run)")
    else:
        show = cands.sort_values(["gene", "cohort", "method"])
        emit(show[["gene", "coarse_class", "cohort", "method", "log2FC_unadj",
                   "log2FC_adj", "pvalue_unadj", "pvalue_adj",
                   "log2FC_shrunk_pct"]].to_string(
            index=False, float_format=lambda x: f"{x:.4f}"))
        emit("")
        med = cands.groupby("gene")["log2FC_shrunk_pct"].median().sort_values(ascending=False)
        emit("median % shrinkage of |log2FC| after composition adjustment, per candidate:")
        emit(med.to_string(float_format=lambda x: f"{x:.1f}"))

    emit("")
    emit("INTERPRETATION GUARDRAIL (review Phase 2.4)")
    emit("-" * 104)
    emit("A candidate that loses significance after composition adjustment is evidence")
    emit("that its apparent association tracked a shift in leukocyte composition rather")
    emit("than a T2D-specific expression change. The converse does NOT hold: surviving")
    emit("adjustment does not establish a T2D-specific effect, because xCell scores are")
    emit("estimated enrichment, not measured composition, and residual confounding")
    emit("remains. Neither direction is evidence about biology on its own.")

    (OUT / "before_after_adjustment_report.txt").write_text("\n".join(lines),
                                                            encoding="utf-8")
    print(f"\nwrote {OUT/'before_after_adjustment_summary.csv'}")
    print(f"wrote {OUT/'before_after_adjustment_by_biotype.csv'}")
    print(f"wrote {OUT/'before_after_named_candidates.csv'}")
    print(f"wrote {OUT/'before_after_adjustment_report.txt'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
