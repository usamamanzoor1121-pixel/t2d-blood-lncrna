#!/usr/bin/env python3
"""
summarise_de_methods.py
=======================
Builds the per-cohort x per-method summary and the within-cohort method-agreement
tables from the outputs of run_de_methods.R.

This is the concrete deliverable behind Phase 4.4 of the Medvedeva review
("report every method, not only the winner. A per-method table of reproducible
genes and best padj. If none yields reproducibility, the null is robust to method
choice — a stronger conclusion than the single-method result.").

Every number written here is computed from the DE result CSVs on disk; nothing is
hard-coded or carried over from the original manuscript.

Outputs (into the same directory as the inputs):
  summary_by_cohort_method.csv  one row per cohort x method
  method_agreement.csv          one row per cohort x method-pair
"""
from __future__ import annotations

import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

DE_DIR = Path(sys.argv[1] if len(sys.argv) > 1 else "results/revised/differential_expression")
MODEL_TAG = sys.argv[2] if len(sys.argv) > 2 else "unadj"
COHORTS = ["GSE221521", "GSE280402", "GSE154881", "GSE153315",
           "GSE185011", "GSE184050", "GSE181143", "GSE114192"]
ALPHA = 0.05


def load(cohort: str, model_tag: str = "unadj") -> dict[str, pd.DataFrame]:
    """Per-gene tables for one cohort and one model, keyed by method.

    Filenames are <COHORT>__<method>__<model_tag>.csv.gz, where model_tag is
    "unadj" or e.g. "adj-PC1+PC2". Provenance lives in the manifest, not in the
    per-gene rows.
    """
    out = {}
    suffix = f"__{model_tag}.csv.gz"
    for path in sorted(DE_DIR.glob(f"{cohort}__*{suffix}")):
        method = path.name[len(cohort) + 2:-len(suffix)]
        out[method] = pd.read_csv(path)
    return out


def main() -> int:
    summary_rows, agree_rows = [], []

    for cohort in COHORTS:
        per_method = load(cohort, MODEL_TAG)
        if not per_method:
            print(f"[{cohort}] no DE outputs found — skipping", file=sys.stderr)
            continue

        manifest_path = DE_DIR / f"{cohort}__manifest__{MODEL_TAG}.json"
        manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}

        for method, df in per_method.items():
            p = df["pvalue"]
            padj = df["padj"]
            n_sig = int((padj < ALPHA).sum())
            # Best padj among genes that actually received one (DESeq2's
            # independent filtering legitimately leaves padj = NA for some genes).
            best_padj = float(padj.min()) if padj.notna().any() else np.nan
            best_row = df.loc[padj.idxmin()] if padj.notna().any() else None

            prov = manifest.get("methods_run", {}).get(method, {})
            summary_rows.append({
                "cohort": cohort,
                "method": method,
                "data_type": manifest.get("data_type", ""),
                "n_case": manifest.get("n_case"),
                "n_ctrl": manifest.get("n_ctrl"),
                "n_genes_tested": manifest.get("n_genes_tested", len(df)),
                "n_padj_lt_0.05": n_sig,
                "n_padj_lt_0.10": int((padj < 0.10).sum()),
                "n_nominal_p_lt_0.05": int((p < 0.05).sum()),
                "n_nominal_p_lt_0.001": int((p < 0.001).sum()),
                "best_padj": best_padj,
                "best_padj_gene": "" if best_row is None else str(best_row["gene"]),
                "best_padj_gene_log2FC": np.nan if best_row is None else float(best_row["log2FC"]),
                "median_abs_log2FC": float(df["log2FC"].abs().median()),
                "n_padj_na": int(padj.isna().sum()),
                "gene_filter": manifest.get("gene_filter", ""),
                "normalization": prov.get("normalization", ""),
                "model_formula": prov.get("model_formula", ""),
                "software_version": prov.get("software_version", ""),
            })

        # --- within-cohort method agreement ----------------------------------
        for m1, m2 in combinations(sorted(per_method), 2):
            a = per_method[m1][["gene", "log2FC", "pvalue", "padj"]]
            b = per_method[m2][["gene", "log2FC", "pvalue", "padj"]]
            j = a.merge(b, on="gene", suffixes=("_1", "_2"))
            ok = j["log2FC_1"].notna() & j["log2FC_2"].notna() & \
                 j["pvalue_1"].notna() & j["pvalue_2"].notna()
            j = j[ok]
            if len(j) < 10:
                continue

            sig1 = set(j.loc[j["padj_1"] < ALPHA, "gene"])
            sig2 = set(j.loc[j["padj_2"] < ALPHA, "gene"])
            union = sig1 | sig2
            jaccard = len(sig1 & sig2) / len(union) if union else np.nan

            # Directional agreement on the nominally-significant-in-either set:
            # the practically relevant question is whether the methods agree on
            # the SIGN of the effect for genes either of them flags.
            flagged = j[(j["pvalue_1"] < 0.05) | (j["pvalue_2"] < 0.05)]
            sign_agree = float((np.sign(flagged["log2FC_1"]) ==
                                np.sign(flagged["log2FC_2"])).mean()) if len(flagged) else np.nan

            agree_rows.append({
                "cohort": cohort,
                "method_1": m1,
                "method_2": m2,
                "n_genes_compared": len(j),
                "pearson_log2FC": float(j["log2FC_1"].corr(j["log2FC_2"])),
                "spearman_log2FC": float(j["log2FC_1"].corr(j["log2FC_2"], method="spearman")),
                "spearman_neglog10p": float(
                    pd.Series(-np.log10(j["pvalue_1"].clip(lower=1e-300))).corr(
                        pd.Series(-np.log10(j["pvalue_2"].clip(lower=1e-300))), method="spearman")),
                "n_sig_1": len(sig1),
                "n_sig_2": len(sig2),
                "n_sig_both": len(sig1 & sig2),
                "jaccard_sig": jaccard,
                "sign_agreement_nominal": sign_agree,
            })

    summary = pd.DataFrame(summary_rows)
    agree = pd.DataFrame(agree_rows)
    summary_path = DE_DIR / f"summary_by_cohort_method__{MODEL_TAG}.csv"
    agree_path = DE_DIR / f"method_agreement__{MODEL_TAG}.csv"
    summary.to_csv(summary_path, index=False)
    agree.to_csv(agree_path, index=False)

    # --- console report ------------------------------------------------------
    pd.set_option("display.width", 200, "display.max_columns", 50)
    print("=" * 100)
    print("PER-COHORT x PER-METHOD SUMMARY  (padj < 0.05 within each cohort)")
    print("=" * 100)
    cols = ["cohort", "method", "n_case", "n_ctrl", "n_genes_tested",
            "n_padj_lt_0.05", "n_nominal_p_lt_0.05", "best_padj", "best_padj_gene"]
    print(summary[cols].to_string(index=False))

    print()
    print("=" * 100)
    print("TOTAL genes reaching padj < 0.05, by method (summed across cohorts)")
    print("=" * 100)
    print(summary.groupby("method")["n_padj_lt_0.05"].agg(["sum", "max"]).to_string())

    print()
    print("=" * 100)
    print("WITHIN-COHORT METHOD AGREEMENT")
    print("=" * 100)
    acols = ["cohort", "method_1", "method_2", "n_genes_compared", "spearman_log2FC",
             "spearman_neglog10p", "n_sig_1", "n_sig_2", "n_sig_both", "jaccard_sig"]
    print(agree[acols].to_string(index=False))

    print()
    print(f"wrote {summary_path}")
    print(f"wrote {agree_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
