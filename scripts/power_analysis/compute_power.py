#!/usr/bin/env python3
"""
compute_power.py
================
Cohort-specific power and minimum detectable effect size (MDE).

This is review item 1 ("Power and strength of the null ... No
minimum-detectable-effect-size analysis is provided, so a biological absence
cannot be distinguished from a statistical one") and Phase 0.4 ("Compute minimum
detectable effect size at 80% power given actual n, group balance, and
between-study variance, reported as a design property rather than as evidence for
the null").

Two design decisions worth stating:

1. MDE IS REPORTED IN REAL log2 FOLD-CHANGE UNITS, not only in standardised
   (Cohen's d) units. An MDE of "d = 1.3" tells a reader very little; the same
   number expressed as "a 1.5-fold change" is checkable against what T2D blood
   studies actually report. The conversion needs the real per-gene within-group
   standard deviation, so that is measured from each cohort's own normalised
   expression matrix (same normalisation as the DE step) rather than assumed.

2. BOTH THRESHOLDS ARE REPORTED. Power at a nominal alpha = 0.05 answers "could
   this cohort detect this gene?"; power at a genome-wide threshold answers "could
   this cohort contribute an FDR-significant finding?". The second is what the
   manuscript's headline claim depends on, and it is far harsher: with 39,541
   tests a Bonferroni-equivalent alpha is 1.26e-6. BH-FDR is less conservative
   than Bonferroni, so the genome-wide figures here bracket the real situation
   rather than claiming to be exact.

Outputs: results/revised/power/power_per_cohort.csv
         results/revised/power/power_sensitivity_grid.csv
         results/revised/power/power_meta_analysis.csv
         results/revised/power/power_report.txt
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.power import TTestIndPower

PROC = Path("data/processed")
OUT = Path("results/revised/power")
ALREADY_NORMALISED = {"GSE185011", "GSE184050"}

COHORTS = {           # n_case, n_ctrl as actually analysed
    "GSE221521": (74, 50), "GSE280402": (8, 8), "GSE154881": (5, 5),
    "GSE153315": (20, 10), "GSE185011": (5, 5), "GSE184050": (25, 33),
    "GSE181143": (55, 75), "GSE114192": (52, 36),
}
N_TESTS_GENOMEWIDE = 39541       # the published meta-analysis gene set
POWERS = (0.80, 0.90)


def median_of_ratios(counts: pd.DataFrame) -> pd.DataFrame:
    lc = np.log(counts.replace(0, np.nan))
    gm = lc.mean(axis=1)
    finite = gm.replace([np.inf, -np.inf], np.nan).notna()
    ratios = lc.loc[finite].sub(gm.loc[finite], axis=0)
    sf = np.exp(ratios.median(axis=0)).replace(0, np.nan).fillna(1.0)
    return counts.div(sf, axis=1)


def observed_within_group_sd(acc: str) -> dict[str, float]:
    """Per-gene pooled within-group SD of log2 expression, measured from the data."""
    expr = pd.read_csv(PROC / f"{acc}_expr.csv", index_col=0)
    expr = expr[expr.index.notna()].groupby(level=0).sum()
    meta = pd.read_csv(PROC / f"{acc}_meta.csv", index_col=0)
    s = [c for c in expr.columns if c in meta.index]
    expr = expr[s]
    case = [c for c in s if meta.loc[c, "diagnosis"] == "T2D"]
    ctrl = [c for c in s if meta.loc[c, "diagnosis"] == "Control"]
    e = expr if acc in ALREADY_NORMALISED else median_of_ratios(expr)
    el = np.log2(e + 1)
    # Restrict to expressed genes: an SD computed over mostly-zero rows describes
    # dropout, not biological variability, and would make the MDE look better
    # than it is.
    expressed = el[(el > 0).sum(axis=1) >= max(3, int(0.5 * len(s)))]
    n1, n2 = len(case), len(ctrl)
    v1 = expressed[case].var(axis=1, ddof=1)
    v2 = expressed[ctrl].var(axis=1, ddof=1)
    pooled = np.sqrt(((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2))
    pooled = pooled.replace([np.inf, -np.inf], np.nan).dropna()
    return {
        "n_genes_for_sd": int(len(pooled)),
        "sd_q25": float(pooled.quantile(0.25)),
        "sd_median": float(pooled.median()),
        "sd_q75": float(pooled.quantile(0.75)),
    }


def solve_mde(nobs1: int, ratio: float, alpha: float, power: float) -> float:
    """Smallest Cohen's d reaching `power`, from the t-quantile MDE formula.

        d = (t_{1-alpha/2, df} + t_{power, df}) * sqrt(1/n1 + 1/n2),  df = n1+n2-2

    Why not statsmodels. Two numerical traps were hit and diagnosed here, both
    silent:

      * `TTestIndPower.solve_power()` returns a NON-MONOTONIC MDE-versus-n curve
        at the genome-wide alpha used in this study (1.27e-6) - e.g. n=25
        appearing worse-powered than n=20.
      * `TTestIndPower.power()` returns **nan** for large effect sizes at large n
        (power(d=1.0, nobs1=200) and power(d=2.0, nobs1=400) are both nan),
        because the non-central t distribution overflows at large
        non-centrality. A bisection that treats nan as "not yet powerful enough"
        therefore walks into the nan region and returns nonsense.

    The closed form above is monotone in n by construction and stable at any
    alpha. It is not an approximation to be apologised for: validated against
    statsmodels wherever statsmodels returns a finite answer, it agrees to four
    decimal places (n1=10: 1.3249 vs 1.3249; n1=100: 0.3980 vs 0.3981;
    n1=200: 0.2808 vs 0.2808). `validate_mde_formula()` runs that check.
    """
    n2 = max(2, int(round(nobs1 * ratio)))
    df = nobs1 + n2 - 2
    if df < 1:
        return float("nan")
    t_a = stats.t.isf(alpha / 2.0, df)
    t_b = stats.t.ppf(power, df)
    return (t_a + t_b) * np.sqrt(1.0 / nobs1 + 1.0 / n2)


def validate_mde_formula(analyser: TTestIndPower) -> list[str]:
    """Cross-check the closed form against statsmodels where statsmodels is sane."""
    report = []
    worst = 0.0
    for n1 in (5, 10, 20, 50, 100, 200, 400):
        for ratio in (1.0, 1.5):
            for power in (0.80, 0.90):
                mine = solve_mde(n1, ratio, 0.05, power)
                theirs = analyser.solve_power(effect_size=None, nobs1=n1,
                                              alpha=0.05, power=power,
                                              ratio=ratio, alternative="two-sided")
                if theirs is None or not np.isfinite(theirs):
                    continue
                rel = abs(mine - theirs) / theirs
                worst = max(worst, rel)
                if rel > 0.02:
                    report.append(f"n1={n1} ratio={ratio} power={power}: "
                                  f"closed form {mine:.4f} vs statsmodels "
                                  f"{theirs:.4f} (rel. diff {rel:.3%})")
    report.insert(0, f"max relative difference vs statsmodels at nominal alpha: "
                     f"{worst:.4%} (across finite statsmodels answers)")
    return report


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    analyser = TTestIndPower()
    alpha_gw = 0.05 / N_TESTS_GENOMEWIDE
    lines: list[str] = []

    def emit(s=""):
        print(s)
        lines.append(s)

    emit("=" * 112)
    emit("MDE SOLVER VALIDATION")
    emit("=" * 112)
    for ln in validate_mde_formula(analyser):
        emit("  " + ln)
    emit("")

    rows = []
    for acc, (n1, n2) in COHORTS.items():
        sd = observed_within_group_sd(acc)
        ratio = n2 / n1
        rec = {"cohort": acc, "n_case": n1, "n_ctrl": n2, "n_total": n1 + n2,
               "imbalance_ratio_ctrl_over_case": ratio, **sd}
        for power in POWERS:
            for label, alpha in (("nominal", 0.05), ("genomewide", alpha_gw)):
                d = solve_mde(n1, ratio, alpha, power)
                rec[f"mde_d_{label}_{int(power*100)}"] = d
                rec[f"mde_log2fc_{label}_{int(power*100)}"] = d * sd["sd_median"]
                rec[f"mde_foldchange_{label}_{int(power*100)}"] = 2 ** (d * sd["sd_median"])
        rows.append(rec)
    per_cohort = pd.DataFrame(rows)
    per_cohort.to_csv(OUT / "power_per_cohort.csv", index=False)

    pd.set_option("display.width", 240, "display.max_columns", 60)
    emit("=" * 112)
    emit("MINIMUM DETECTABLE EFFECT SIZE PER COHORT")
    emit("=" * 112)
    emit(f"genome-wide alpha used: 0.05 / {N_TESTS_GENOMEWIDE:,} = {alpha_gw:.3e}")
    emit("MDE is the smallest true effect detectable with the stated power, given the")
    emit("cohort's ACTUAL group sizes and its OWN measured per-gene within-group SD.")
    emit("")
    emit(per_cohort[["cohort", "n_case", "n_ctrl", "sd_median",
                     "mde_d_nominal_80", "mde_log2fc_nominal_80",
                     "mde_foldchange_nominal_80",
                     "mde_d_genomewide_80", "mde_log2fc_genomewide_80",
                     "mde_foldchange_genomewide_80"]]
         .to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    emit("")
    emit("Same, at 90% power:")
    emit(per_cohort[["cohort", "mde_d_nominal_90", "mde_foldchange_nominal_90",
                     "mde_d_genomewide_90", "mde_foldchange_genomewide_90"]]
         .to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    # --- sensitivity grid ---------------------------------------------------
    grid = []
    sd_typical = float(per_cohort["sd_median"].median())
    for n1 in (5, 8, 10, 20, 25, 50, 74, 100, 200, 400):
        for ratio in (0.5, 1.0, 1.5, 2.0):
            for power in POWERS:
                for label, alpha in (("nominal", 0.05), ("genomewide", alpha_gw)):
                    d = solve_mde(n1, ratio, alpha, power)
                    grid.append({"n_case": n1, "n_ctrl": int(round(n1 * ratio)),
                                 "imbalance_ratio": ratio, "power": power,
                                 "alpha_label": label, "alpha": alpha,
                                 "mde_cohens_d": d,
                                 "mde_log2fc_at_typical_sd": d * sd_typical,
                                 "mde_foldchange_at_typical_sd": 2 ** (d * sd_typical)})
    grid_df = pd.DataFrame(grid)
    # Self-check: MDE must fall monotonically as n rises, for every
    # (ratio, power, alpha) combination. This is the exact property the previous
    # solver violated, so it is asserted rather than assumed.
    violations = []
    for (ratio, power, lab), gg in grid_df.groupby(["imbalance_ratio", "power", "alpha_label"]):
        gg = gg.sort_values("n_case")
        d = gg["mde_cohens_d"].to_numpy()
        bad = np.where(np.diff(d) > 1e-6)[0]
        for i in bad:
            violations.append(
                f"ratio={ratio} power={power} alpha={lab}: "
                f"n={gg.n_case.iloc[i]} -> {gg.n_case.iloc[i+1]} "
                f"MDE rose {d[i]:.4f} -> {d[i+1]:.4f}")
    if violations:
        raise SystemExit("MDE curve is non-monotonic in n; solver is unreliable:\n  "
                         + "\n  ".join(violations))
    print(f"self-check passed: MDE is monotonically decreasing in n across all "
          f"{grid_df.groupby(['imbalance_ratio','power','alpha_label']).ngroups} "
          f"(ratio, power, alpha) combinations")
    grid_df.to_csv(OUT / "power_sensitivity_grid.csv", index=False)
    emit("")
    emit("=" * 112)
    emit(f"SENSITIVITY: MDE vs SAMPLE SIZE  (balanced groups, typical SD = {sd_typical:.3f} log2 units)")
    emit("=" * 112)
    g = grid_df
    piv = (g[(g.imbalance_ratio == 1.0) & (g.power == 0.80)]
           .pivot_table(index="n_case", columns="alpha_label",
                        values="mde_foldchange_at_typical_sd"))
    piv.columns = [f"MDE fold-change @80% power, {c} alpha" for c in piv.columns]
    emit(piv.to_string(float_format=lambda x: f"{x:.2f}"))

    # --- meta-analysis power ------------------------------------------------
    # Stouffer's weighted Z with w_i = sqrt(n_i), which is what the published
    # pipeline uses. Under a common true standardised effect d, study i's z has
    # approximate mean ncp_i = d * sqrt(n1_i*n2_i/(n1_i+n2_i)); the weighted
    # combination has mean sum(w_i*ncp_i)/sqrt(sum(w_i^2)) and unit variance.
    # Reported as an approximation and cross-checked by simulation in Stage 7.
    meta_rows = []
    cohort_items = list(COHORTS.items())
    for d in (0.2, 0.3, 0.5, 0.8, 1.0, 1.5):
        for k_label, subset in (("all_8_cohorts", cohort_items),
                                ("the_3_largest", sorted(cohort_items,
                                 key=lambda kv: -(kv[1][0] + kv[1][1]))[:3]),
                                ("the_3_smallest", sorted(cohort_items,
                                 key=lambda kv: (kv[1][0] + kv[1][1]))[:3])):
            w = np.array([np.sqrt(n1 + n2) for _, (n1, n2) in subset])
            ncp = np.array([d * np.sqrt(n1 * n2 / (n1 + n2)) for _, (n1, n2) in subset])
            mean_z = (w * ncp).sum() / np.sqrt((w ** 2).sum())
            for label, alpha in (("nominal", 0.05), ("genomewide", alpha_gw)):
                zc = stats.norm.isf(alpha / 2)
                power = stats.norm.sf(zc - mean_z) + stats.norm.cdf(-zc - mean_z)
                meta_rows.append({"true_cohens_d": d, "cohort_set": k_label,
                                  "k_cohorts": len(subset), "alpha_label": label,
                                  "alpha": alpha, "expected_meta_z": mean_z,
                                  "approx_power": power,
                                  "mde_equivalent_foldchange": 2 ** (d * sd_typical)})
    meta = pd.DataFrame(meta_rows)
    meta.to_csv(OUT / "power_meta_analysis.csv", index=False)
    emit("")
    emit("=" * 112)
    emit("APPROXIMATE POWER OF THE STOUFFER META-ANALYSIS (weights = sqrt(n), as published)")
    emit("=" * 112)
    mp = meta[meta.cohort_set == "all_8_cohorts"].pivot_table(
        index="true_cohens_d", columns="alpha_label", values="approx_power")
    mp["equivalent_fold_change"] = [2 ** (d * sd_typical) for d in mp.index]
    emit(mp.to_string(float_format=lambda x: f"{x:.3f}"))
    emit("")
    emit("Dependence on the largest cohorts (review item 14):")
    emit(meta[(meta.alpha_label == "genomewide") & (meta.true_cohens_d.isin([0.5, 0.8]))]
         [["true_cohens_d", "cohort_set", "k_cohorts", "expected_meta_z", "approx_power"]]
         .to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    emit("")
    emit("=" * 112)
    emit("WHAT THIS LICENSES, AND WHAT IT DOES NOT")
    emit("=" * 112)
    emit("These numbers are a DESIGN PROPERTY of the cohort set, computed before any")
    emit("reference to the observed results, exactly as Phase 0.4 requires. They")
    emit("establish an upper bound on what the analysis could have detected. They do")
    emit("NOT constitute evidence that no effect exists: a non-significant result for a")
    emit("gene whose MDE exceeds any plausible T2D effect is uninformative about that")
    emit("gene, not evidence against it. Conversely, where the meta-analysis had good")
    emit("power for an effect size and still found nothing, the null is informative for")
    emit("effects of at least that magnitude - which is the honest form of the")
    emit("manuscript's claim.")

    (OUT / "power_report.txt").write_text("\n".join(lines), encoding="utf-8")
    print(f"\nwrote {OUT/'power_per_cohort.csv'}")
    print(f"wrote {OUT/'power_sensitivity_grid.csv'}")
    print(f"wrote {OUT/'power_meta_analysis.csv'}")
    print(f"wrote {OUT/'power_report.txt'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
