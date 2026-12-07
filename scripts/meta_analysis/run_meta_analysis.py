#!/usr/bin/env python3
"""
run_meta_analysis.py — Stage 6 step 2: the three-track cross-cohort synthesis.

Three tracks, each with its own gene universe and its own correction families
(docs/decision_reports/meta_analysis_coverage_bias.md amendment A1):

  A protein_coding  context and a comparison baseline for Track B.
                    NOT evidence about lncRNA biology.
  B lncRNA          the PRIMARY track for the manuscript's own question.
  C combined        secondary context; never substituted for Track B.

Every DE method is carried through and reported (review 4.4). No method is
selected for producing the smallest p-values.

For every gene x method x model the output carries, side by side:
  * fixed-effect inverse-variance pooling (effect size + 95% CI)
  * random-effects DerSimonian-Laird, flagged unstable below 5 cohorts
  * Cochran's Q, its p, I^2, tau^2
  * Stouffer weighted-Z, reproducing the original manuscript's method
  * the published concordance-discounted effect score
  * directional concordance with BOTH exact binomial nulls
  * the binomial replication weight (a sensitivity variant, not a method)

Statistical significance and effect-size consistency stay in separate columns
and are never combined into one score.

Usage:
  python3 scripts/meta_analysis/run_meta_analysis.py [--min-cohorts 3]
      [--leave-out GSE184050] [--tag NAME]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from meta_core import (benjamini_hochberg, binomial_replication_weight,  # noqa: E402
                       directional_concordance, fixed_effect, heterogeneity,
                       published_effect_score, random_effects,
                       stouffer_weighted_z)

OUT = Path("results/revised/meta_analysis")
WHOLE_BLOOD = ["GSE221521", "GSE280402", "GSE154881", "GSE153315",
               "GSE184050", "GSE181143", "GSE114192"]
TRACKS = {"A_protein_coding": "protein_coding",
          "B_lncRNA": "lncRNA",
          "C_combined": None}
#: Coverage strata, fixed in docs/stage6_design.md before results existed.
STRATA = [3, 4, 5, 6, 7]


def stratum(k: int) -> str:
    return f"{int(k)}_cohorts" if k < 7 else "7_cohorts"


def synthesise(df: pd.DataFrame) -> dict:
    """All synthesis statistics for one gene x method x model."""
    beta = df["log2FC"].to_numpy(float)
    se = df["se"].to_numpy(float)
    p = df["pvalue"].to_numpy(float)
    stat = df["stat"].to_numpy(float)
    n = df["n_total"].to_numpy(float)

    fe = fixed_effect(beta, se)
    re = random_effects(beta, se)
    het = heterogeneity(beta, se)
    # Direction comes from log2FC, NOT from `stat`. edgeR's glmQLFTest reports
    # an F statistic, which is always positive: using it as the sign would make
    # every cohort appear to agree and inflate the combined z. Measured, not
    # hypothetical - it produced 6,634 "significant" protein-coding genes for
    # edgeR against 2-33 for every other method before this was fixed. For the
    # signed statistics (Wald z, moderated t, Welch t) sign(stat) == sign(beta),
    # so this is also faithful to the original manuscript's sign(t_stat).
    st = stouffer_weighted_z(p, beta, n)
    pub = published_effect_score(beta, n)
    dc = directional_concordance(beta)

    return dict(
        n_cohorts_contributing=int(np.isfinite(beta).sum()),
        n_cohorts_with_se=fe["k"],
        cohorts=";".join(sorted(df["cohort"])),
        fe_log2FC=fe["beta"], fe_se=fe["se"], fe_ci_low=fe["ci_low"],
        fe_ci_high=fe["ci_high"], fe_z=fe["z"], fe_p=fe["p"],
        re_log2FC=re["beta"], re_se=re["se"], re_ci_low=re["ci_low"],
        re_ci_high=re["ci_high"], re_p=re["p"], re_tau2=re["tau2"],
        re_unstable_k_lt_5=re["unstable"],
        het_Q=het["Q"], het_Q_p=het["Q_p"], het_I2=het["I2"],
        stouffer_z=st["z"], stouffer_p=st["p"],
        published_concordance=pub["concordance"],
        published_weighted_log2FC=pub["weighted_log2FC"],
        published_multiplier=pub["multiplier"],
        published_effect_score=pub["effect_score"],
        n_pos=dc["n_pos"], n_neg=dc["n_neg"], n_zero=dc["n_zero"],
        concordance=dc["concordance"], major_direction=dc["major_direction"],
        concordance_p_posthoc=dc["p_posthoc"],
        concordance_p_prespecified=dc["p_prespecified"],
        binomial_replication_weight=binomial_replication_weight(beta),
        min_abs_log2FC=float(np.nanmin(np.abs(beta))) if np.isfinite(beta).any() else np.nan,
        max_abs_log2FC=float(np.nanmax(np.abs(beta))) if np.isfinite(beta).any() else np.nan,
    )


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-cohorts", type=int, default=3)
    ap.add_argument("--leave-out", default=None,
                    help="drop one cohort (sensitivity analysis)")
    ap.add_argument("--tag", default="",
                    help="suffix for output filenames")
    a = ap.parse_args()

    cohorts = [c for c in WHOLE_BLOOD if c != a.leave_out]
    suffix = f"__{a.tag}" if a.tag else ""
    print(f"Stage 6 meta-analysis | cohorts: {len(cohorts)} "
          f"({'all whole blood' if not a.leave_out else 'excluding ' + a.leave_out}) "
          f"| min cohorts per gene: {a.min_cohorts}")

    long = pd.read_csv(OUT / "de_long.csv.gz")
    cov = pd.read_csv(OUT / "gene_cohort_coverage.csv.gz")
    long = long[long.cohort.isin(cohorts)].copy()
    long = long.merge(cov[["canonical_id", "canonical_symbol", "track",
                           "coarse_class", "biotype"]],
                      on="canonical_id", how="left")

    all_results = []
    for method in sorted(long.method.unique()):
        for model in sorted(long[long.method == method].model.unique()):
            sub = long[(long.method == method) & (long.model == model)]
            sub = sub[np.isfinite(sub.log2FC)]
            k = sub.groupby("canonical_id").cohort.nunique()
            keep = k[k >= a.min_cohorts].index
            sub = sub[sub.canonical_id.isin(keep)]
            if sub.empty:
                print(f"  {method:<12}{model:<14} no gene reaches "
                      f"{a.min_cohorts} cohorts; nothing computed")
                continue
            rows = []
            for cid, g in sub.groupby("canonical_id", sort=True):
                r = synthesise(g)
                r["canonical_id"] = cid
                r["method"] = method
                r["model"] = model
                rows.append(r)
            res = pd.DataFrame(rows)
            res = res.merge(cov[["canonical_id", "canonical_symbol", "track",
                                 "coarse_class", "biotype"]],
                            on="canonical_id", how="left")
            res["coverage_stratum"] = res.n_cohorts_contributing.map(stratum)
            all_results.append(res)
            print(f"  {method:<12}{model:<14}{len(res):>7} genes synthesised "
                  f"(>= {a.min_cohorts} cohorts)")

    if not all_results:
        print("No results produced.")
        return 1
    res = pd.concat(all_results, ignore_index=True)

    # -- multiple testing ----------------------------------------------------
    # Each track is its own testing universe, so BH is applied WITHIN a track,
    # never once across all three (Track C's rows overlap A's and B's). Families
    # were fixed in docs/stage6_design.md before any result existed:
    #   primary  track x method x model x coverage stratum
    #   also reported, never substituted:  track x method x model
    PADJ = (("padj_fe", "fe_p"), ("padj_stouffer", "stouffer_p"),
            ("padj_re", "re_p"))

    def add_bh(frame: pd.DataFrame) -> pd.DataFrame:
        f = frame.copy()
        for col, _ in PADJ:
            f[col + "_stratum"] = np.nan
            f[col + "_global"] = np.nan
        f["bh_family_size_stratum"] = 0
        f["bh_family_size_global"] = 0
        for (method, model), g in f.groupby(["method", "model"], sort=False):
            idx = g.index
            for col, src in PADJ:
                f.loc[idx, col + "_global"] = benjamini_hochberg(
                    f.loc[idx, src].to_numpy(float))
            f.loc[idx, "bh_family_size_global"] = len(idx)
            for _, gs in g.groupby("coverage_stratum", sort=False):
                i = gs.index
                for col, src in PADJ:
                    f.loc[i, col + "_stratum"] = benjamini_hochberg(
                        f.loc[i, src].to_numpy(float))
                f.loc[i, "bh_family_size_stratum"] = len(i)
        # bh_method and cohort_set are constant for the whole file; they live in
        # meta_track_summary.csv instead of being repeated on every row, which
        # on 86k rows is several megabytes of identical strings.
        return f

    # -- write per track ------------------------------------------------------
    OUT.mkdir(parents=True, exist_ok=True)
    summary = []
    for tname, cls in TRACKS.items():
        t = res if cls is None else res[res.track.eq(cls)]
        if t.empty:
            print(f"  {tname:<18}  no genes in this track")
            continue
        t = add_bh(t).sort_values(["method", "model", "fe_p"])
        # 6 significant figures: full float repr on ~86k rows x 40 numeric
        # columns is tens of megabytes of digits no analysis uses.
        t.to_csv(OUT / f"meta_{tname}{suffix}.csv.gz", index=False,
                 float_format="%.6g")
        sig_fe = int((t.padj_fe_stratum < 0.05).sum())
        sig_st = int((t.padj_stouffer_stratum < 0.05).sum())
        print(f"  {tname:<18}{len(t):>8} rows   BH<0.05: "
              f"fixed-effect {sig_fe}, Stouffer {sig_st}")
        summary.append(dict(track=tname, n_rows=len(t),
                            n_genes=int(t.canonical_id.nunique()),
                            n_sig_fixed_effect_stratum=sig_fe,
                            n_sig_stouffer_stratum=sig_st,
                            n_sig_fixed_effect_global=int((t.padj_fe_global < 0.05).sum()),
                            cohort_set=";".join(cohorts),
                            bh_method="Benjamini-Hochberg",
                            min_cohorts=a.min_cohorts))
    pd.DataFrame(summary).to_csv(OUT / f"meta_track_summary{suffix}.csv", index=False)
    print(f"wrote -> {OUT}/meta_*{suffix}.csv.gz")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
