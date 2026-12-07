#!/usr/bin/env python3
"""
pooled_vs_meta_matched.py — a LIKE-FOR-LIKE pooled vs meta-analysis comparison.

The raw counts from the two designs are not comparable: the pooled ComBat-seq
analysis runs on 6 raw-count cohorts and the genes surviving a pooled
filterByExpr (7,942), while the primary meta-analysis runs on 7 cohorts and
every gene reaching 3 of them (15,096). Putting those two numbers side by side
would overstate or understate the difference depending on which way the universes
happen to fall.

This script makes the comparison fair by force:
  * the same 6 cohorts (the raw-count whole-blood set)
  * the same gene set (those the pooled analysis actually tested)
  * BH applied within that same family in every arm

Usage:  python3 scripts/meta_analysis/pooled_vs_meta_matched.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from meta_core import benjamini_hochberg  # noqa: E402

OUT = Path("results/revised/meta_analysis")
POOLED_COHORTS = ["GSE221521", "GSE280402", "GSE154881", "GSE153315",
                  "GSE181143", "GSE114192"]


def main() -> int:
    pooled = pd.read_csv(OUT / "pooled_combat_seq.csv.gz")
    universe = set(pooled[pooled.analysis.eq("pooled_combat_seq")].gene)
    print(f"matched universe: {len(universe):,} genes "
          f"(those the pooled analysis tested)")
    print(f"matched cohorts : {len(POOLED_COHORTS)} raw-count whole-blood cohorts")

    rows = []
    for analysis, g in pooled.groupby("analysis"):
        g = g[g.gene.isin(universe)].copy()
        g["padj_matched"] = benjamini_hochberg(g.pvalue.to_numpy(float))
        rows.append(dict(approach=analysis, n_genes=len(g),
                         n_fdr_lt_0_05=int((g.padj_matched < 0.05).sum()),
                         median_abs_log2FC=float(g.log2FC.abs().median()),
                         design="pooled (all samples as one experiment)"))

    # The meta-analysis arm, restricted to the same cohorts and the same genes.
    meta = pd.read_csv(OUT / "meta_C_combined__no_GSE184050.csv.gz")
    meta = meta[meta.model.eq("unadj") & meta.canonical_id.isin(universe)]
    for method, g in meta.groupby("method"):
        g = g.copy()
        g["padj_matched"] = benjamini_hochberg(g.fe_p.to_numpy(float))
        rows.append(dict(approach=f"meta_analysis_fixed_effect_{method}",
                         n_genes=len(g),
                         n_fdr_lt_0_05=int((g.padj_matched < 0.05).sum()),
                         median_abs_log2FC=float(g.fe_log2FC.abs().median()),
                         design="per-cohort meta-analysis (effect must hold in "
                                "each cohort)"))
    t = pd.DataFrame(rows).sort_values("n_fdr_lt_0_05", ascending=False)
    t["matched_universe_size"] = len(universe)
    t["cohorts"] = ";".join(POOLED_COHORTS)
    t.to_csv(OUT / "pooled_vs_meta_matched.csv", index=False)

    print("\nSame cohorts, same genes, same correction family:")
    print(t[["approach", "n_genes", "n_fdr_lt_0_05",
             "median_abs_log2FC"]].to_string(index=False))
    print(f"\nwrote -> {OUT}/pooled_vs_meta_matched.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
