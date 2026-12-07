#!/usr/bin/env python3
"""
simulate_criteria.py — Stage 7 part 2: benchmark the replication criteria.

Review item 13: the Stouffer-with-concordance-discount procedure's
false-positive rate and power under realistic heterogeneity were never
evaluated. This evaluates them, on THIS cohort structure rather than on seven
idealised equal cohorts: real group sizes, each cohort's own empirical
standard-error distribution, the real coverage distribution, and the real
protein-coding/lncRNA coverage imbalance (lncRNAs 39.6% at 3 cohorts vs
protein-coding 5.7%).

CRITERIA BENCHMARKED, operationalised so each is an actual decision rule:

  V1_V2_stouffer_global   Stouffer weighted-Z + BH over all genes.
                          V1 and V2 differ ONLY in identifier handling, which
                          is inert outside scenario H, so they are one arm here
                          and are separated in H. Reported, not glossed.
  V3_stouffer_stratum     + BH within coverage stratum.
  V4_stouffer_stratum_conc  + require exact-binomial directional concordance
                          p < 0.05. Note this makes a 3-cohort gene
                          undeclarable by construction (its best possible
                          post-hoc p is 0.25) - whether that is appropriate
                          penalisation or excessive is precisely what the
                          benchmark is for.
  FE_global / FE_stratum  fixed-effect inverse-variance + BH. Reference arms,
                          since Stage 6 reports them as primary.

NOTHING IS PROMOTED FOR FINDING MORE. The decision rule in
docs/stage7_design.md 2.6 explicitly allows the conclusion that no criterion
performs adequately.

Usage:
  python3 scripts/stage7/simulate_criteria.py [--genes 2000] [--reps 200]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "meta_analysis"))
from meta_core import benjamini_hochberg  # noqa: E402

OUT = Path("results/revised/stage7")
MASTER_SEED = 20261113
ALPHA = 0.05
#: Effect sizes in log2 fold change, tied to the Stage 7a power analysis:
#: 1.20-fold is where power was measured at 0.048, 1.36-fold at 0.678.
FOLD = {"small_1.20x": np.log2(1.20), "moderate_1.36x": np.log2(1.36),
        "large_1.60x": np.log2(1.60), "very_large_2.0x": 1.0}
TRUE_FRAC = 0.10          # fraction of genes carrying a true effect
CRITERIA = ["V1_V2_stouffer_global", "V3_stouffer_stratum",
            "V4_stouffer_stratum_conc", "FE_global", "FE_stratum"]


# ==========================================================================
# the simulator
# ==========================================================================
class Structure:
    """The real cohort/coverage structure, loaded once."""

    def __init__(self) -> None:
        p = pd.read_csv(OUT / "simulation_parameters.csv")
        self.cohorts = list(p.cohort)
        self.n_total = p.n_total.to_numpy(float)
        z = np.load(OUT / "simulation_se_quantiles.npz")
        self.se_q = np.vstack([z[c] for c in self.cohorts])      # 7 x 999
        cov = pd.read_csv(OUT / "simulation_coverage_distribution.csv")
        self.cov_frac = {}
        for track in ("protein_coding", "lncRNA"):
            s = cov[cov.track.eq(track)].sort_values("n_cohorts")
            self.cov_frac[track] = (s.n_cohorts.to_numpy(int),
                                    s.fraction.to_numpy(float))
        # Real biotype mix among genes evaluable at >= 3 cohorts.
        tot = {t: int(cov[cov.track.eq(t)].track_total.iloc[0])
               for t in ("protein_coding", "lncRNA")}
        self.p_lnc = tot["lncRNA"] / (tot["lncRNA"] + tot["protein_coding"])

    def draw(self, rng, n_genes: int):
        """Coverage mask, SEs and biotype labels for one replicate."""
        is_lnc = rng.random(n_genes) < self.p_lnc
        k = np.empty(n_genes, int)
        for track, sel in (("lncRNA", is_lnc), ("protein_coding", ~is_lnc)):
            ks, fr = self.cov_frac[track]
            if sel.any():
                k[sel] = rng.choice(ks, size=int(sel.sum()), p=fr / fr.sum())
        nC = len(self.cohorts)
        # Which k cohorts measure each gene: rank a uniform draw per row and
        # keep the k smallest. Equivalent to sampling k of nC without
        # replacement per gene, but vectorised (a per-gene Python loop here
        # dominates the whole benchmark's runtime).
        ranks = np.argsort(np.argsort(rng.random((n_genes, nC)), axis=1), axis=1)
        mask = ranks < k[:, None]
        # SE drawn from each cohort's OWN empirical quantile grid.
        # se_q is (nCohorts x 999 quantiles); draw one quantile per gene per
        # cohort from that cohort's OWN empirical SE distribution.
        idx = rng.integers(0, self.se_q.shape[1], size=(n_genes, nC))
        se = self.se_q[np.arange(nC)[None, :], idx]
        return mask, se, is_lnc, k


def observed(rng, true_beta, se, mask):
    """Observed per-cohort estimates: beta ~ N(true, se)."""
    b = true_beta + rng.normal(0.0, 1.0, size=se.shape) * se
    b = np.where(mask, b, np.nan)
    s = np.where(mask, se, np.nan)
    return b, s


# ==========================================================================
# the criteria, vectorised over genes
# ==========================================================================
def evaluate(b, s, mask, n_total):
    """Return per-gene statistics for every criterion arm."""
    with np.errstate(divide="ignore", invalid="ignore"):
        w = np.where(mask, 1.0 / s ** 2, 0.0)
        sw = w.sum(axis=1)
        fe_beta = np.where(sw > 0, np.nansum(np.where(mask, w * b, 0.0), axis=1) / sw,
                           np.nan)
        fe_se = np.where(sw > 0, np.sqrt(1.0 / sw), np.nan)
        fe_z = fe_beta / fe_se
        fe_p = 2 * stats.norm.sf(np.abs(fe_z))

        # per-cohort two-sided p from the simulated estimate
        zc = np.where(mask, b / s, np.nan)
        pc = 2 * stats.norm.sf(np.abs(zc))
        pc = np.clip(pc, 1e-300, 1.0)
        zi = stats.norm.isf(pc / 2) * np.sign(np.where(mask, b, 0.0))
        ws = np.where(mask, np.sqrt(n_total)[None, :], 0.0)
        denom = np.sqrt((ws ** 2).sum(axis=1))
        st_z = np.where(denom > 0,
                        np.nansum(np.where(mask, ws * zi, 0.0), axis=1) / denom,
                        np.nan)
        st_p = 2 * stats.norm.sf(np.abs(st_z))

    npos = (np.where(mask, b, np.nan) > 0).sum(axis=1)
    nneg = (np.where(mask, b, np.nan) < 0).sum(axis=1)
    k = npos + nneg
    nmaj = np.maximum(npos, nneg)
    conc_p = np.where(k > 0,
                      np.minimum(1.0, 2 * stats.binom.sf(nmaj - 1, np.maximum(k, 1), 0.5)),
                      np.nan)
    return dict(fe_beta=fe_beta, fe_p=fe_p, st_p=st_p, conc_p=conc_p,
                k=mask.sum(axis=1))


def bh_by_stratum(p, k):
    out = np.full(p.shape, np.nan)
    for kk in np.unique(k):
        i = np.where(k == kk)[0]
        out[i] = benjamini_hochberg(p[i])
    return out


def decisions(stat, k):
    """Significance calls for each criterion arm."""
    d = {}
    d["V1_V2_stouffer_global"] = benjamini_hochberg(stat["st_p"]) < ALPHA
    v3 = bh_by_stratum(stat["st_p"], k)
    d["V3_stouffer_stratum"] = v3 < ALPHA
    d["V4_stouffer_stratum_conc"] = (v3 < ALPHA) & (stat["conc_p"] < ALPHA)
    d["FE_global"] = benjamini_hochberg(stat["fe_p"]) < ALPHA
    d["FE_stratum"] = bh_by_stratum(stat["fe_p"], k) < ALPHA
    return d


def auc(score, truth):
    """Mann-Whitney AUC of score against a binary truth vector."""
    pos, neg = score[truth], score[~truth]
    if not len(pos) or not len(neg):
        return np.nan
    r = stats.rankdata(np.concatenate([pos, neg]))
    return float((r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2)
                 / (len(pos) * len(neg)))


# ==========================================================================
# scenarios
# ==========================================================================
def build_true(rng, scenario, mask, is_lnc, delta):
    """True per-cohort effects, and which genes genuinely have an effect."""
    n, nC = mask.shape
    true = np.zeros((n, nC))
    has = np.zeros(n, bool)
    if scenario == "A_complete_null":
        return true, has
    has = rng.random(n) < TRUE_FRAC
    if scenario in ("B_shared_effect", "E_small_effects", "F_moderate_large",
                    "G_unequal_coverage", "J_cohort_confounding"):
        true[has] = delta
    elif scenario == "C_partial_replication":
        for i in np.where(has)[0]:
            c = np.where(mask[i])[0]
            take = rng.choice(c, size=max(1, len(c) // 2), replace=False)
            true[i, take] = delta
    elif scenario == "D_opposing_effects":
        for i in np.where(has)[0]:
            c = np.where(mask[i])[0]
            sign = rng.choice([-1.0, 1.0], size=len(c))
            true[i, c] = delta * sign
    true = np.where(mask, true, 0.0)
    return true, has


def run_scenario(struct, scenario, delta, n_genes, reps, seed0, label):
    rows = []
    for rep in range(reps):
        rng = np.random.default_rng([MASTER_SEED, seed0, rep])
        mask, se, is_lnc, k = struct.draw(rng, n_genes)
        true, has = build_true(rng, scenario, mask, is_lnc, delta)
        b, s = observed(rng, true, se, mask)
        if scenario == "J_cohort_confounding":
            # A per-cohort offset unrelated to the biological signal, applied
            # to EVERY gene in that cohort - batch, not biology.
            off = rng.normal(0.0, 0.15, size=len(struct.cohorts))
            b = b + off[None, :]
        stat = evaluate(b, s, mask, struct.n_total)
        dec = decisions(stat, stat["k"])
        for crit, call in dec.items():
            call = np.where(np.isfinite(call), call, False).astype(bool)
            tp = int((call & has).sum()); fp = int((call & ~has).sum())
            fn = int((~call & has).sum()); tn = int((~call & ~has).sum())
            score = -np.log10(np.clip(stat["st_p"] if "stouffer" in crit
                                      else stat["fe_p"], 1e-300, 1))
            rows.append(dict(
                scenario=label, criterion=crit, rep=rep,
                n_genes=n_genes, n_true=int(has.sum()),
                tp=tp, fp=fp, fn=fn, tn=tn,
                fpr=fp / max(1, fp + tn),
                fwer=int(fp > 0),
                fdr=fp / max(1, tp + fp) if (tp + fp) else 0.0,
                sensitivity=tp / max(1, tp + fn) if has.any() else np.nan,
                specificity=tn / max(1, tn + fp),
                ppv=tp / max(1, tp + fp) if (tp + fp) else np.nan,
                npv=tn / max(1, tn + fn),
                auc=auc(score, has) if has.any() else np.nan,
                bias=float(np.nanmean(stat["fe_beta"][has] - delta)) if has.any() else np.nan,
                # stratified
                sens_lnc=(int((call & has & is_lnc).sum())
                          / max(1, int((has & is_lnc).sum()))) if (has & is_lnc).any() else np.nan,
                sens_pc=(int((call & has & ~is_lnc).sum())
                         / max(1, int((has & ~is_lnc).sum()))) if (has & ~is_lnc).any() else np.nan,
                fpr_lnc=(int((call & ~has & is_lnc).sum())
                         / max(1, int((~has & is_lnc).sum()))),
                fpr_pc=(int((call & ~has & ~is_lnc).sum())
                        / max(1, int((~has & ~is_lnc).sum()))),
                sens_k3=(int((call & has & (stat["k"] == 3)).sum())
                         / max(1, int((has & (stat["k"] == 3)).sum()))) if (has & (stat["k"] == 3)).any() else np.nan,
                sens_k7=(int((call & has & (stat["k"] == 7)).sum())
                         / max(1, int((has & (stat["k"] == 7)).sum()))) if (has & (stat["k"] == 7)).any() else np.nan,
                fpr_k3=(int((call & ~has & (stat["k"] == 3)).sum())
                        / max(1, int((~has & (stat["k"] == 3)).sum()))),
                fpr_k7=(int((call & ~has & (stat["k"] == 7)).sum())
                        / max(1, int((~has & (stat["k"] == 7)).sum()))),
                delta_log2FC=delta))
    return rows


def scenario_H(struct, n_genes, reps):
    """Identifier fragmentation: one true gene split across two identifiers.

    Asks the question the decision report raised - does harmonisation prevent
    artificial loss of replication, and can it create artificial replication?
    """
    rows = []
    delta = FOLD["moderate_1.36x"]
    for rep in range(reps):
        rng = np.random.default_rng([MASTER_SEED, 808, rep])
        mask, se, is_lnc, k = struct.draw(rng, n_genes)
        has = rng.random(n_genes) < TRUE_FRAC
        true = np.where(mask, np.where(has[:, None], delta, 0.0), 0.0)
        b, s = observed(rng, true, se, mask)
        # FRAGMENTED view: each gene's cohorts are split between two symbol
        # vintages, so neither fragment sees the full cohort set.
        half = rng.random(mask.shape) < 0.5
        m1, m2 = mask & half, mask & ~half
        for name, mm in (("harmonised (one gene)", mask),
                         ("fragmented: vintage A", m1),
                         ("fragmented: vintage B", m2)):
            keep = mm.sum(axis=1) >= 3           # the >=3 cohort rule
            if keep.sum() < 10:
                continue
            stat = evaluate(np.where(mm, b, np.nan), np.where(mm, s, np.nan),
                            mm, struct.n_total)
            dec = decisions({kk: vv[keep] for kk, vv in stat.items()},
                            stat["k"][keep])
            hh = has[keep]
            for crit, call in dec.items():
                call = np.where(np.isfinite(call), call, False).astype(bool)
                tp = int((call & hh).sum()); fp = int((call & ~hh).sum())
                fn = int((~call & hh).sum()); tn = int((~call & ~hh).sum())
                rows.append(dict(
                    scenario="H_identifier_fragmentation", view=name,
                    criterion=crit, rep=rep,
                    n_genes_retained=int(keep.sum()), n_true=int(hh.sum()),
                    sensitivity=tp / max(1, tp + fn) if hh.any() else np.nan,
                    fpr=fp / max(1, fp + tn),
                    fdr=fp / max(1, tp + fp) if (tp + fp) else 0.0,
                    delta_log2FC=delta))
    return rows


def scenario_I(struct, n_genes, reps):
    """Selection bias: pick the strongest genes, then 'validate' on the same data."""
    rows = []
    for rep in range(reps):
        rng = np.random.default_rng([MASTER_SEED, 909, rep])
        mask, se, is_lnc, k = struct.draw(rng, n_genes)
        # COMPLETE NULL - nothing is really different anywhere.
        b, s = observed(rng, np.zeros_like(se), se, mask)
        stat = evaluate(b, s, mask, struct.n_total)
        order = np.argsort(np.nan_to_num(stat["st_p"], nan=1.0))
        for topn in (50, 100, 200, 500):
            sel = order[:topn]
            sub = {kk: vv[sel] for kk, vv in stat.items()}
            dec = decisions(sub, stat["k"][sel])
            for crit, call in dec.items():
                call = np.where(np.isfinite(call), call, False).astype(bool)
                rows.append(dict(
                    scenario="I_selection_bias", top_n=topn, criterion=crit,
                    rep=rep,
                    pct_called_significant=100 * float(call.mean()),
                    mean_concordance_p=float(np.nanmean(sub["conc_p"])),
                    note="truth is the COMPLETE NULL: every call is a false positive"))
    return rows


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", type=int, default=2000)
    ap.add_argument("--reps", type=int, default=200)
    a = ap.parse_args()
    struct = Structure()
    print(f"Stage 7 simulation benchmark | {a.genes} genes x {a.reps} replicates "
          f"per scenario | master seed {MASTER_SEED}")
    print(f"  cohorts: {', '.join(struct.cohorts)}")
    print(f"  lncRNA fraction among evaluable genes: {struct.p_lnc:.3f}\n")

    plan = [
        ("A_complete_null", "A_complete_null", 0.0, 101),
        ("B_shared_effect", "B_shared_effect", FOLD["moderate_1.36x"], 202),
        ("C_partial_replication", "C_partial_replication", FOLD["moderate_1.36x"], 303),
        ("D_opposing_effects", "D_opposing_effects", FOLD["moderate_1.36x"], 404),
        ("E_small_effects", "E_small_effects", FOLD["small_1.20x"], 505),
        ("F_moderate_large", "F_moderate_large", FOLD["large_1.60x"], 606),
        ("G_unequal_coverage", "G_unequal_coverage", FOLD["moderate_1.36x"], 707),
    ]
    rows = []
    for label, scen, delta, seed0 in plan:
        r = run_scenario(struct, scen, delta, a.genes, a.reps, seed0, label)
        rows += r
        d = pd.DataFrame(r)
        print(f"  {label:<24} done  "
              + "  ".join(f"{c.split('_')[0]}:FPR={d[d.criterion.eq(c)].fpr.mean():.4f}"
                          for c in ["V3_stouffer_stratum", "FE_stratum"]))
    pd.DataFrame(rows).to_csv(OUT / "simulation_raw.csv.gz", index=False)

    hr = scenario_H(struct, a.genes, a.reps)
    pd.DataFrame(hr).to_csv(OUT / "simulation_H_fragmentation.csv.gz", index=False)
    print("  H_identifier_fragmentation done")
    ir = scenario_I(struct, a.genes, a.reps)
    pd.DataFrame(ir).to_csv(OUT / "simulation_I_selection_bias.csv.gz", index=False)
    print("  I_selection_bias done")

    # J handled inside run_scenario with its own offset
    jr = run_scenario(struct, "J_cohort_confounding", FOLD["moderate_1.36x"],
                      a.genes, a.reps, 1010, "J_cohort_confounding")
    pd.DataFrame(jr).to_csv(OUT / "simulation_J_confounding.csv.gz", index=False)
    print("  J_cohort_confounding done")

    # ---- summary with Monte-Carlo 95% intervals ---------------------------
    allrows = pd.DataFrame(rows + jr)
    met = ["fpr", "fwer", "fdr", "sensitivity", "specificity", "ppv", "npv",
           "auc", "bias", "sens_lnc", "sens_pc", "fpr_lnc", "fpr_pc",
           "sens_k3", "sens_k7", "fpr_k3", "fpr_k7"]
    agg = []
    for (sc, cr), g in allrows.groupby(["scenario", "criterion"]):
        row = dict(scenario=sc, criterion=cr, n_reps=len(g),
                   delta_log2FC=float(g.delta_log2FC.iloc[0]))
        for m in met:
            v = g[m].to_numpy(float)
            v = v[np.isfinite(v)]
            if not len(v):
                row[m] = np.nan
                row[m + "_lo"] = np.nan
                row[m + "_hi"] = np.nan
                continue
            row[m] = float(v.mean())
            row[m + "_lo"] = float(np.percentile(v, 2.5))
            row[m + "_hi"] = float(np.percentile(v, 97.5))
        agg.append(row)
    summ = pd.DataFrame(agg)
    summ.to_csv(OUT / "simulation_performance.csv", index=False)

    print("\nFalse-positive control under the COMPLETE NULL (scenario A):")
    a0 = summ[summ.scenario.eq("A_complete_null")]
    print(a0[["criterion", "fpr", "fpr_lo", "fpr_hi", "fwer", "fdr"]]
          .to_string(index=False))
    print(f"\nwrote -> {OUT}/simulation_performance.csv and the raw per-replicate "
          f"tables")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
