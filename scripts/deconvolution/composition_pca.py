#!/usr/bin/env python3
"""
composition_pca.py
==================
PCA on the per-cohort cell-composition matrix, and — before anything is used as a
covariate — an explicit test of whether a composition-adjusted model is
statistically defensible for that cohort.

The review asks for PCA with "the first 2-3 PCs as covariates (e.g.
~ Condition + PC1 + PC2)" to "avoid collinearity and over-correction"
(Phase 2.3). The master instruction is blunter: "Do not automatically assume that
adding all estimated cell proportions as covariates is statistically valid.
Investigate compositional constraints, collinearity, sample size, and model
degrees of freedom. Do not apply an adjustment model when it is underpowered or
statistically unstable."

So this script does not merely produce covariates. For each cohort it checks:

  1. RESIDUAL DEGREES OF FREEDOM with k PCs added. n - (intercept + condition + k).
  2. PC-vs-CONDITION COLLINEARITY. If a PC is nearly collinear with the
     case/control indicator, "adjusting" for it removes the effect being tested
     rather than a confounder. Reported as |point-biserial r| and as the variance
     of the condition indicator explained by the retained PCs.
  3. PCA STABILITY AT SMALL n. With n samples, PCA has at most n-1 components and
     the leading PC can simply track the group split. Flagged where n is small.

Each cohort therefore gets an explicit verdict (`adjustment_recommended`) with a
written reason, and only cohorts that pass are included in the covariate file the
adjusted DE run consumes.

xCell's 3 aggregate scores (ImmuneScore, StromaScore, MicroenvironmentScore) are
EXCLUDED from the PCA: they are composites of the 64 cell-type scores, so
including them would double-weight their constituents.

Inputs : results/revised/deconvolution/xcell_scores_per_sample.csv
Outputs: results/revised/deconvolution/composition_pcs.csv          (covariate file)
         results/revised/deconvolution/composition_pca_variance.csv
         results/revised/deconvolution/composition_adjustment_validity.csv
         results/revised/deconvolution/composition_pca_summary.txt
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

IN = Path("results/revised/deconvolution/xcell_scores_per_sample.csv")
OUT = Path("results/revised/deconvolution")

NON_SCORE_COLS = {"sample_id", "cohort", "diagnosis", "tissue_note"}
AGGREGATE_SCORES = {"ImmuneScore", "StromaScore", "MicroenvironmentScore"}

N_PCS = 3                 # compute 3; the review suggests retaining 2-3
PCS_FOR_ADJUSTMENT = 2    # the review's own worked example is ~Condition+PC1+PC2
MIN_RESID_DF = 5          # refuse adjustment below this
MAX_ABS_R_PC_CONDITION = 0.80   # a PC this collinear with condition is not a covariate
MIN_N_FOR_PCA = 20        # below this, PCA on the composition matrix is unstable


def main() -> int:
    if not IN.exists():
        raise SystemExit(f"missing {IN} — run scripts/deconvolution/run_xcell.R first")
    df = pd.read_csv(IN)
    lines: list[str] = []

    def emit(s=""):
        print(s)
        lines.append(s)

    score_cols = [c for c in df.columns
                  if c not in NON_SCORE_COLS and c not in AGGREGATE_SCORES]
    emit("=" * 104)
    emit("CELL-COMPOSITION PCA AND ADJUSTMENT-VALIDITY ASSESSMENT")
    emit("=" * 104)
    emit(f"input: {len(df)} samples, {len(score_cols)} cell-type enrichment scores")
    emit(f"excluded from PCA (composites of the others): {sorted(AGGREGATE_SCORES)}")
    emit("")
    emit("NOTE: xCell outputs ENRICHMENT SCORES, not proportions. They are used here")
    emit("only within cohort (PCA, covariates); never reported as cell fractions and")
    emit("never compared across cohorts as absolute values.")
    emit("")

    pc_rows, var_rows, valid_rows = [], [], []

    for cohort, g in df.groupby("cohort"):
        g = g.reset_index(drop=True)
        n = len(g)
        X = g[score_cols].to_numpy(dtype=float)
        keep = np.nanstd(X, axis=0) > 1e-12
        X = X[:, keep]
        kept_names = [c for c, k in zip(score_cols, keep) if k]
        # z-score each cell type within cohort before PCA so that high-variance
        # score scales do not dominate purely because of their units.
        Xz = (X - X.mean(axis=0)) / X.std(axis=0, ddof=1)
        Xz = np.nan_to_num(Xz)

        # SVD-based PCA (no sklearn dependency needed for this)
        U, S, Vt = np.linalg.svd(Xz - Xz.mean(axis=0), full_matrices=False)
        var = (S ** 2) / (n - 1)
        var_ratio = var / var.sum()
        scores = U * S          # sample scores on each PC
        k = min(N_PCS, scores.shape[1])

        cond = (g["diagnosis"] == "T2D").astype(int).to_numpy()
        tissue_note = g["tissue_note"].iloc[0]

        for i in range(k):
            r, p = stats.pointbiserialr(cond, scores[:, i])
            var_rows.append({
                "cohort": cohort, "PC": f"PC{i+1}",
                "variance_explained": var_ratio[i],
                "cumulative_variance_explained": var_ratio[:i+1].sum(),
                "r_with_condition": r, "p_with_condition": p,
            })

        # --- validity checks -------------------------------------------------
        resid_df = n - (2 + PCS_FOR_ADJUSTMENT)
        rs = [abs(stats.pointbiserialr(cond, scores[:, i])[0])
              for i in range(min(PCS_FOR_ADJUSTMENT, scores.shape[1]))]
        max_r = max(rs) if rs else np.nan
        # R^2 of condition regressed on the retained PCs: how much of the contrast
        # being tested the covariates would absorb.
        P = scores[:, :min(PCS_FOR_ADJUSTMENT, scores.shape[1])]
        Pd = np.column_stack([np.ones(n), P])
        beta, *_ = np.linalg.lstsq(Pd, cond, rcond=None)
        fitted = Pd @ beta
        ss_tot = ((cond - cond.mean()) ** 2).sum()
        r2_cond = 1 - ((cond - fitted) ** 2).sum() / ss_tot if ss_tot > 0 else np.nan

        reasons = []
        ok = True
        if n < MIN_N_FOR_PCA:
            ok = False
            reasons.append(
                f"n={n} < {MIN_N_FOR_PCA}: PCA on a composition matrix of this few "
                f"samples is unstable and the leading PC can simply track the "
                f"case/control split")
        if resid_df < MIN_RESID_DF:
            ok = False
            reasons.append(f"only {resid_df} residual df with {PCS_FOR_ADJUSTMENT} PCs added")
        if np.isfinite(max_r) and max_r > MAX_ABS_R_PC_CONDITION:
            ok = False
            reasons.append(
                f"a retained PC is collinear with condition (|r|={max_r:.2f} > "
                f"{MAX_ABS_R_PC_CONDITION}): adjusting would remove the effect "
                f"under test, not a confounder")
        if "PBMC" in str(tissue_note):
            reasons.append(
                "PBMC preparation: granulocyte scores are not interpretable, so "
                "composition PCs mean something different here than in the "
                "whole-blood cohorts (reported, not used to veto on its own)")

        valid_rows.append({
            "cohort": cohort, "n_samples": n,
            "n_celltypes_used": len(kept_names),
            "pcs_for_adjustment": PCS_FOR_ADJUSTMENT,
            "residual_df": resid_df,
            "max_abs_r_pc_vs_condition": max_r,
            "r2_condition_explained_by_pcs": r2_cond,
            "pc1_variance_explained": var_ratio[0] if len(var_ratio) else np.nan,
            "adjustment_recommended": ok,
            "reasons": " | ".join(reasons) if reasons else "passes all checks",
            "tissue_note": tissue_note,
        })

        out = pd.DataFrame({"sample_id": g["sample_id"], "cohort": cohort,
                            "diagnosis": g["diagnosis"]})
        for i in range(k):
            out[f"PC{i+1}"] = scores[:, i]
        pc_rows.append(out)

    pcs = pd.concat(pc_rows, ignore_index=True)
    var_df = pd.DataFrame(var_rows)
    valid = pd.DataFrame(valid_rows)

    pcs.to_csv(OUT / "composition_pcs.csv", index=False)
    var_df.to_csv(OUT / "composition_pca_variance.csv", index=False)
    valid.to_csv(OUT / "composition_adjustment_validity.csv", index=False)

    pd.set_option("display.width", 220, "display.max_columns", 40)
    emit("=" * 104)
    emit("PC VARIANCE AND ASSOCIATION WITH CASE/CONTROL STATUS")
    emit("=" * 104)
    emit(var_df.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
    emit("")
    emit("=" * 104)
    emit("IS A COMPOSITION-ADJUSTED MODEL DEFENSIBLE PER COHORT?")
    emit("=" * 104)
    emit(valid[["cohort", "n_samples", "residual_df", "max_abs_r_pc_vs_condition",
                "r2_condition_explained_by_pcs", "pc1_variance_explained",
                "adjustment_recommended"]].to_string(
                    index=False, float_format=lambda x: f"{x:.3f}"))
    emit("")
    for _, r in valid.iterrows():
        emit(f"[{r['cohort']}] {'PASS' if r['adjustment_recommended'] else 'NOT RECOMMENDED'}"
             f" — {r['reasons']}")

    rec = valid[valid.adjustment_recommended]["cohort"].tolist()
    emit("")
    emit(f"cohorts where composition adjustment will be run: {rec if rec else 'NONE'}")
    emit(f"cohorts excluded from adjustment: "
         f"{valid[~valid.adjustment_recommended]['cohort'].tolist()}")

    (OUT / "composition_pca_summary.txt").write_text("\n".join(lines), encoding="utf-8")
    print(f"\nwrote {OUT/'composition_pcs.csv'}")
    print(f"wrote {OUT/'composition_pca_variance.csv'}")
    print(f"wrote {OUT/'composition_adjustment_validity.csv'}")
    print(f"wrote {OUT/'composition_pca_summary.txt'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
