#!/usr/bin/env python3
"""
simulation_params.py — Stage 7: extract the REAL structure the simulations must
preserve.

The point of benchmarking replication criteria on simulated data is to learn how
they behave on *this* cohort structure, not on seven idealised equal cohorts.
So the parameters are measured from the committed Stage 6 inputs rather than
invented:

  * the actual seven whole-blood group sizes
  * each cohort's own empirical standard-error distribution
  * the observed coverage distribution (genes measured in 3..7 cohorts)
  * the observed per-biotype coverage imbalance, so lncRNAs stay concentrated
    at low coverage exactly as they are in the data

Writes results/revised/stage7/simulation_parameters.csv (reported before any
scenario runs) and a .npz of the empirical SE quantiles the simulator samples.

Usage:  python3 scripts/stage7/simulation_params.py
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

META = Path("results/revised/meta_analysis")
OUT = Path("results/revised/stage7")
WHOLE_BLOOD = ["GSE221521", "GSE280402", "GSE154881", "GSE153315",
               "GSE184050", "GSE181143", "GSE114192"]
#: Welch's is the method with the widest gene coverage and is the original
#: manuscript's own test, so its SE distribution is the one simulated.
REF_METHOD = "welch_t"
SE_QUANTILES = np.linspace(0.001, 0.999, 999)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    long = pd.read_csv(META / "de_long.csv.gz")
    d = long[long.cohort.isin(WHOLE_BLOOD) & long.method.eq(REF_METHOD)
             & long.model.eq("unadj")]

    rows, se_grid = [], {}
    for c in WHOLE_BLOOD:
        s = d[d.cohort.eq(c)]
        se = s.se.to_numpy(float)
        se = se[np.isfinite(se) & (se > 0)]
        beta = s.log2FC.to_numpy(float)
        beta = beta[np.isfinite(beta)]
        se_grid[c] = np.quantile(se, SE_QUANTILES)
        rows.append(dict(
            cohort=c, n_case=int(s.n_case.iloc[0]), n_ctrl=int(s.n_ctrl.iloc[0]),
            n_total=int(s.n_total.iloc[0]), n_genes_tested=len(s),
            se_median=float(np.median(se)), se_q10=float(np.quantile(se, 0.10)),
            se_q90=float(np.quantile(se, 0.90)),
            observed_log2FC_sd=float(np.std(beta))))
    params = pd.DataFrame(rows).sort_values("n_total", ascending=False)

    # -- coverage distribution, overall and by biotype -----------------------
    cov = pd.read_csv(META / "gene_cohort_coverage.csv.gz")
    cov = cov[cov.n_whole_blood_cohorts_measured >= 3]
    cov_rows = []
    for track in ["protein_coding", "lncRNA", "other", "ALL"]:
        s = cov if track == "ALL" else cov[cov.track.eq(track)]
        n = len(s)
        for k in range(3, 8):
            cov_rows.append(dict(track=track, n_cohorts=k,
                                 n_genes=int((s.n_whole_blood_cohorts_measured == k).sum()),
                                 fraction=float((s.n_whole_blood_cohorts_measured == k).mean())
                                 if n else np.nan, track_total=n))
    covdf = pd.DataFrame(cov_rows)

    # -- which cohorts actually measure a k-coverage gene --------------------
    part = []
    for c in WHOLE_BLOOD:
        n = int(cov.cohorts.str.contains(c).sum())
        part.append(dict(cohort=c, n_genes_measuring=n,
                         participation_rate=n / max(1, len(cov))))
    partdf = pd.DataFrame(part)

    params.to_csv(OUT / "simulation_parameters.csv", index=False)
    covdf.to_csv(OUT / "simulation_coverage_distribution.csv", index=False)
    partdf.to_csv(OUT / "simulation_cohort_participation.csv", index=False)
    np.savez(OUT / "simulation_se_quantiles.npz",
             quantiles=SE_QUANTILES, **se_grid)

    print("Simulation parameters, measured from committed Stage 6 inputs")
    print(f"  reference method for SE: {REF_METHOD} (unadjusted model)\n")
    print(params.to_string(index=False))
    print("\ncoverage distribution of genes with >= 3 whole-blood cohorts:")
    piv = covdf.pivot_table(index="n_cohorts", columns="track", values="n_genes",
                            fill_value=0)
    print(piv.to_string())
    print("\nlncRNA concentration at low coverage is preserved by construction:")
    for t in ("protein_coding", "lncRNA"):
        s = covdf[covdf.track.eq(t)]
        print(f"   {t:<15} {int(s.track_total.iloc[0]):>6} genes; "
              f"{100 * s[s.n_cohorts == 3].fraction.iloc[0]:.1f}% at 3 cohorts, "
              f"{100 * s[s.n_cohorts == 7].fraction.iloc[0]:.1f}% at 7")
    print(f"\nwrote -> {OUT}/simulation_parameters.csv, "
          f"simulation_coverage_distribution.csv, "
          f"simulation_cohort_participation.csv, simulation_se_quantiles.npz")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
