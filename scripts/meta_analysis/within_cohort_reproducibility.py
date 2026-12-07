#!/usr/bin/env python3
"""
within_cohort_reproducibility.py
================================
Asks a question the original analysis never asked: *within* each cohort, how much
FDR-significant signal is there, and how much of it replicates in any other cohort?

Why this matters. The original pipeline computed per-cohort p-values and then
applied Benjamini-Hochberg correction ONLY at the cross-cohort meta-analysis level
(02_meta_analysis_deg.py applies multipletests() once, to pvalue_meta). No
per-cohort FDR was ever computed or reported, so the manuscript's headline — "0 of
39,541 genes reach padj < 0.05" — describes the meta-analysis alone and is silent
on whether individual cohorts contain signal at all. That distinction is central to
review items 11 and 15 (framing / conclusion overreach): "no reproducible
cross-cohort signal" and "no signal anywhere" are very different claims, and only
the first is supported.

This script computes both, on the ORIGINAL pipeline's own output and its own gene
universe, so the result cannot be an artefact of the revision's harmonised
edgeR::filterByExpr gene filter. The equivalent numbers on the harmonised universe
come from summarise_de_methods.py; both are reported in
docs/stage2_de_methods_report.md.

Inputs : data/tables/per_cohort_deg_all.csv  (original pipeline output, unmodified)
Outputs: results/revised/meta_analysis/within_cohort_fdr.csv
         results/revised/meta_analysis/within_cohort_sig_gene_recurrence.csv
"""
from __future__ import annotations

import itertools
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

SRC = Path("data/tables/per_cohort_deg_all.csv")
OUT = Path("results/revised/meta_analysis")
ALPHA = 0.05


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(SRC)

    rows, sig_sets, tested_sets = [], {}, {}
    for acc, g in d.groupby("cohort"):
        p = g["pvalue"].to_numpy()
        ok = np.isfinite(p)
        padj = np.full(len(p), np.nan)
        if ok.any():
            padj[ok] = multipletests(p[ok], method="fdr_bh")[1]
        g = g.assign(padj_within=padj)
        sig_sets[acc] = set(g.loc[g["padj_within"] < ALPHA, "gene"])
        tested_sets[acc] = set(g["gene"])
        rows.append({
            "cohort": acc,
            "n_case": int(g["n_case"].iloc[0]),
            "n_ctrl": int(g["n_ctrl"].iloc[0]),
            "n_genes_tested": len(g),
            "n_padj_lt_0.05_within_cohort": len(sig_sets[acc]),
            "pct_of_tested_genes": round(100 * len(sig_sets[acc]) / len(g), 3),
            "n_nominal_p_lt_0.05": int((g["pvalue"] < ALPHA).sum()),
            "best_pvalue": float(np.nanmin(p)) if ok.any() else np.nan,
        })

    summary = pd.DataFrame(rows).sort_values(
        "n_padj_lt_0.05_within_cohort", ascending=False)

    # --- recurrence: in how many cohorts is each significant gene significant? --
    recur = Counter()
    for sg in sig_sets.values():
        for gene in sg:
            recur[gene] += 1
    recur_df = (pd.DataFrame({"gene": list(recur), "n_cohorts_significant": list(recur.values())})
                .sort_values("n_cohorts_significant", ascending=False))
    # How many cohorts was each gene even testable in? A gene cannot replicate in a
    # cohort that never measured it, so recurrence must be read against coverage.
    recur_df["n_cohorts_tested_in"] = recur_df["gene"].map(
        lambda gname: sum(gname in t for t in tested_sets.values()))

    union_n = len(recur_df)
    dist = recur_df["n_cohorts_significant"].value_counts().sort_index()

    summary.to_csv(OUT / "within_cohort_fdr.csv", index=False)
    recur_df.to_csv(OUT / "within_cohort_sig_gene_recurrence.csv", index=False)

    pd.set_option("display.width", 200, "display.max_columns", 30)
    print("=" * 104)
    print("WITHIN-COHORT FDR ON THE ORIGINAL WELCH'S P-VALUES")
    print("(never computed or reported in the original manuscript, which applied BH")
    print(" only to the cross-cohort meta-analysis p-values)")
    print("=" * 104)
    print(summary.to_string(index=False))

    print()
    print("=" * 104)
    print("CROSS-COHORT REPLICATION OF THAT WITHIN-COHORT SIGNAL")
    print("=" * 104)
    print(f"union of all genes FDR-significant in at least one cohort: {union_n}")
    for k, v in dist.items():
        print(f"  significant in exactly {k} cohort(s): {v:6d} genes "
              f"({100 * v / union_n:5.1f}% of the union)")
    multi = recur_df[recur_df["n_cohorts_significant"] >= 2]
    if len(multi):
        print(f"\n  the {len(multi)} gene(s) significant in >=2 cohorts:")
        print(multi.to_string(index=False))

    # --- pairwise Jaccard among cohorts that actually carry signal ------------
    signal_cohorts = [a for a, sg in sig_sets.items() if len(sg) > 50]
    print(f"\ncohorts with >50 within-cohort FDR-significant genes: "
          f"{signal_cohorts if signal_cohorts else 'none beyond one'}")
    if len(signal_cohorts) >= 2:
        for a, b in itertools.combinations(signal_cohorts, 2):
            both_tested = tested_sets[a] & tested_sets[b]
            ia, ib = sig_sets[a] & both_tested, sig_sets[b] & both_tested
            j = len(ia & ib) / len(ia | ib) if (ia | ib) else float("nan")
            print(f"  {a} vs {b}: tested_in_both={len(both_tested)}, "
                  f"sig_{a}={len(ia)}, sig_{b}={len(ib)}, both={len(ia & ib)}, Jaccard={j:.4f}")
    else:
        print("  -> a pairwise Jaccard comparison of signal-bearing cohorts is not")
        print("     computable: only one cohort carries substantial within-cohort signal.")

    print(f"\nwrote {OUT / 'within_cohort_fdr.csv'}")
    print(f"wrote {OUT / 'within_cohort_sig_gene_recurrence.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
