#!/usr/bin/env python3
"""
pbmc_sensitivity.py — Stage 6 step 5: GSE185011 analysed separately.

GSE185011 is PBMC, not whole blood (docs/decision_reports/
gse185011_pbmc_tissue_mismatch.md). It is never pooled with the whole-blood
cohorts and never contributes to a primary result. This script asks only the
limited question the decision permits: are the directions it reports consistent
with the whole-blood meta-analysis?

WHAT THIS IS NOT. PBMC agreement is NOT independent whole-blood replication.
PBMC is a leukocyte subset of whole blood with granulocytes removed, so a shared
direction can arise from the same cells measured twice rather than from
independent confirmation. Every output here is labelled cross-tissue
exploratory evidence.

A further limitation, carried from Stage 5: of 164 attempted signature
transfers into this cohort, 116 were skipped for insufficient gene overlap. The
PBMC cohort's measured gene space is far from the whole-blood one, so the genes
comparable here are a biased subset.

Usage:  python3 scripts/meta_analysis/pbmc_sensitivity.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from meta_core import benjamini_hochberg  # noqa: E402

OUT = Path("results/revised/meta_analysis")
PBMC = "GSE185011"
LABEL = "cross-tissue exploratory evidence; NOT whole-blood replication"


def main() -> int:
    long = pd.read_csv(OUT / "de_long.csv.gz")
    pb = long[long.cohort.eq(PBMC) & np.isfinite(long.log2FC)].copy()
    if pb.empty:
        print(f"{PBMC} has no usable rows; nothing computed.")
        return 0

    # The cohort has no raw counts, so only limma-trend and Welch's ran. A
    # single cohort cannot be meta-analysed: these are its own DE results,
    # re-adjusted within the cohort, not a synthesis.
    rows = []
    for (method, model), g in pb.groupby(["method", "model"]):
        g = g.copy()
        g["padj_within_cohort"] = benjamini_hochberg(g.pvalue.to_numpy(float))
        rows.append(g)
    pb = pd.concat(rows, ignore_index=True)
    pb["evidence_class"] = LABEL

    cov = pd.read_csv(OUT / "gene_cohort_coverage.csv.gz")
    pb = pb.merge(cov[["canonical_id", "canonical_symbol", "track",
                       "coarse_class"]], on="canonical_id", how="left")
    pb.to_csv(OUT / "pbmc_cohort_results.csv.gz", index=False)

    print(f"{PBMC} (PBMC), analysed alone")
    for (method, model), g in pb.groupby(["method", "model"]):
        print(f"   {method:<12}{model:<14}{len(g):>7} genes   "
              f"BH<0.05 within cohort: {int((g.padj_within_cohort < 0.05).sum())}")

    # -- directional consistency with the whole-blood result ------------------
    wb_path = OUT / "meta_C_combined.csv.gz"
    if not wb_path.exists():
        print("whole-blood meta-analysis not found; comparison skipped")
        return 0
    wb = pd.read_csv(wb_path)
    out_rows = []
    for (method, model), g in pb.groupby(["method", "model"]):
        # Compare against whichever whole-blood method is available; the PBMC
        # cohort's own methods (limma_trend, welch_t) may not all have a
        # whole-blood counterpart, which is itself reported.
        for wmethod in sorted(wb.method.unique()):
            w = wb[wb.method.eq(wmethod) & wb.model.eq("unadj")]
            m = g.merge(w[["canonical_id", "fe_log2FC", "padj_fe_stratum",
                           "concordance"]], on="canonical_id", how="inner")
            if m.empty:
                continue
            same = np.sign(m.log2FC) == np.sign(m.fe_log2FC)
            # Restrict to genes the whole-blood analysis actually flagged, where
            # a shared direction would mean something; reported with its n.
            flagged = m[m.padj_fe_stratum < 0.05]
            out_rows.append(dict(
                pbmc_method=method, pbmc_model=model,
                whole_blood_method=wmethod,
                n_shared_genes=len(m),
                pct_same_direction=round(100 * float(same.mean()), 2),
                n_wb_significant=len(flagged),
                pct_same_direction_among_wb_significant=(
                    round(100 * float((np.sign(flagged.log2FC)
                                       == np.sign(flagged.fe_log2FC)).mean()), 2)
                    if len(flagged) else np.nan),
                evidence_class=LABEL))
    comp = pd.DataFrame(out_rows)
    comp.to_csv(OUT / "pbmc_vs_wholeblood_direction.csv", index=False)
    print("\ndirectional consistency with the whole-blood meta-analysis")
    print("(50% is the chance expectation; this is NOT replication evidence)")
    if not comp.empty:
        print(comp.to_string(index=False))
    print(f"\nwrote -> {OUT}/pbmc_cohort_results.csv.gz, "
          f"pbmc_vs_wholeblood_direction.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
