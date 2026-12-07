#!/usr/bin/env python3
"""
leave_one_out.py — Stage 7 part 3: does any result depend on one cohort?

Review item 14: small-cohort instability was never quantified, and cohorts of
5-vs-5 and 20-vs-10 sit alongside one of 74-vs-50. This removes each
whole-blood cohort in turn and recomputes the meta-analysis from the COMMITTED
Stage 6 per-cohort estimates. No differential expression is recomputed.

VECTORISED, AND CHECKED AGAINST STAGE 6. Eight analyses x three tracks x four
methods x two models is too slow through Stage 6's per-gene loop, so the
synthesis here is vectorised over genes. That is only safe if it agrees with
the validated implementation, so the full-cohort arm is compared against the
committed Stage 6 output and the maximum deviation is reported. If they
disagree, this script is wrong, not Stage 6.

STABILITY CLASSES were fixed in docs/stage7_design.md 3.2 BEFORE any
leave-one-out result was computed:

  highly stable     significant in the full analysis AND all 7 leave-one-out
                    analyses, no sign change, pooled effect within +/-25%
  moderately stable significant in the full analysis AND >= 5 of 7, no sign change
  cohort-dependent  significant in the full analysis but < 5 of 7, or a sign change
  inconclusive      not significant in the full analysis, or < 3 cohorts remain

LEAVE-ONE-OUT STABILITY IS NOT INDEPENDENT REPLICATION. It reuses the same
samples; it measures whether a result rests on one cohort, nothing more.

Usage:  python3 scripts/stage7/leave_one_out.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "meta_analysis"))
from meta_core import benjamini_hochberg  # noqa: E402

META = Path("results/revised/meta_analysis")
OUT = Path("results/revised/stage7")
WHOLE_BLOOD = ["GSE221521", "GSE280402", "GSE154881", "GSE153315",
               "GSE184050", "GSE181143", "GSE114192"]
MIN_COHORTS = 3
ALPHA = 0.05
EFFECT_TOLERANCE = 0.25            # fixed in the design document
MIN_LOO_SIGNIFICANT = 5            # of 7, fixed in the design document

#: Tracked individually (Stage 7 design 3.5). Being on this list is NOT
#: evidence of biological importance.
TRACKED = ["GABPB1-AS1", "ZBED3", "LINC02044", "DIAPH1", "GIMAP7",
           "ANKRD18A", "LGALS9C", "MCTS1", "SNHG19", "CRISP3", "RTL10",
           "CD248", "HBD", "H1-5", "ADGRG1", "SMDT1", "BAIAP2-DT", "TXNIP"]


def synthesise_matrix(B, S, N):
    """Vectorised fixed-effect, heterogeneity, Stouffer and concordance.

    B, S are genes x cohorts with NaN where a cohort does not contribute.
    """
    m = np.isfinite(B) & np.isfinite(S) & (S > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        w = np.where(m, 1.0 / S ** 2, 0.0)
        sw = w.sum(axis=1)
        beta = np.where(sw > 0, np.nansum(np.where(m, w * B, 0.0), axis=1) / sw, np.nan)
        se = np.where(sw > 0, np.sqrt(1.0 / sw), np.nan)
        z = beta / se
        p = 2 * stats.norm.sf(np.abs(z))
        Q = np.nansum(np.where(m, w * (B - beta[:, None]) ** 2, 0.0), axis=1)
        k = m.sum(axis=1)
        df = np.maximum(k - 1, 0)
        I2 = np.where(Q > 0, np.maximum(0.0, (Q - df) / np.where(Q > 0, Q, 1)) * 100, 0.0)
        I2 = np.where(k >= 2, I2, np.nan)
        # Stouffer weighted-Z, direction from log2FC (the Stage 6 fix)
        pc = np.clip(2 * stats.norm.sf(np.abs(np.where(m, B / S, np.nan))), 1e-300, 1)
        zi = stats.norm.isf(pc / 2) * np.sign(np.where(m, B, 0.0))
        ws = np.where(m, np.sqrt(N)[None, :], 0.0)
        den = np.sqrt((ws ** 2).sum(axis=1))
        stz = np.where(den > 0, np.nansum(np.where(m, ws * zi, 0.0), axis=1) / den, np.nan)
        stp = 2 * stats.norm.sf(np.abs(stz))
    npos = (np.where(m, B, np.nan) > 0).sum(axis=1)
    nneg = (np.where(m, B, np.nan) < 0).sum(axis=1)
    ks = npos + nneg
    nmaj = np.maximum(npos, nneg)
    concp = np.where(ks > 0, np.minimum(1.0, 2 * stats.binom.sf(nmaj - 1,
                                                                np.maximum(ks, 1), 0.5)),
                     np.nan)
    conc = np.where(ks > 0, nmaj / np.maximum(ks, 1), np.nan)
    return dict(k=k, fe_log2FC=beta, fe_se=se, fe_p=p, het_I2=I2,
                stouffer_p=stp, concordance=conc, concordance_p=concp,
                ci_low=beta - 1.96 * se, ci_high=beta + 1.96 * se)


def bh_by_stratum(p, k):
    out = np.full(p.shape, np.nan)
    for kk in np.unique(k[np.isfinite(k)]):
        i = np.where(k == kk)[0]
        out[i] = benjamini_hochberg(p[i])
    return out


def analyse(long, cohorts, track_map, method, model):
    """One meta-analysis over a given cohort set, for one method x model."""
    d = long[long.cohort.isin(cohorts) & long.method.eq(method)
             & long.model.eq(model) & np.isfinite(long.log2FC)]
    if d.empty:
        return None
    B = d.pivot_table(index="canonical_id", columns="cohort", values="log2FC")
    S = d.pivot_table(index="canonical_id", columns="cohort", values="se")
    # The two pivots need not share an index: 19 committed rows have a log2FC
    # but no derivable SE (a zero test statistic), so they appear in B and not
    # in S. Align on B's index and let the NaN SE drop those cells out of the
    # inverse-variance weighting, which is what Stage 6 does too.
    B = B.reindex(columns=cohorts)
    S = S.reindex(index=B.index, columns=cohorts)
    N = (d.groupby("cohort").n_total.first().reindex(cohorts).to_numpy(float))
    keep = (np.isfinite(B.to_numpy(float)) & np.isfinite(S.to_numpy(float))).sum(axis=1) >= MIN_COHORTS
    B, S = B[keep], S[keep]
    r = synthesise_matrix(B.to_numpy(float), S.to_numpy(float), N)
    out = pd.DataFrame(r, index=B.index).reset_index()
    out["track"] = out.canonical_id.map(track_map)
    # BH within track x coverage stratum, matching Stage 6's primary family.
    out["padj_fe_stratum"] = np.nan
    for tr in out.track.dropna().unique():
        i = out.index[out.track.eq(tr)]
        out.loc[i, "padj_fe_stratum"] = bh_by_stratum(
            out.loc[i, "fe_p"].to_numpy(float), out.loc[i, "k"].to_numpy(float))
    return out


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    long = pd.read_csv(META / "de_long.csv.gz")
    long = long[long.cohort.isin(WHOLE_BLOOD)]
    cov = pd.read_csv(META / "gene_cohort_coverage.csv.gz")
    track_map = dict(zip(cov.canonical_id, cov.track))

    combos = (long.groupby(["method", "model"]).size().reset_index()
              .query("method != 'limma_trend'")[["method", "model"]]
              .itertuples(index=False, name=None))
    combos = list(combos)

    # ---- the full analysis, and the agreement check against Stage 6 -------
    full = {}
    for method, model in combos:
        full[(method, model)] = analyse(long, WHOLE_BLOOD, track_map, method, model)

    ref = pd.read_csv(META / "meta_C_combined.csv.gz")
    checks = []
    for (method, model), f in full.items():
        r = ref[ref.method.eq(method) & ref.model.eq(model)]
        if r.empty or f is None:
            continue
        j = f.merge(r[["canonical_id", "fe_log2FC", "fe_p", "het_I2"]],
                    on="canonical_id", suffixes=("_loo", "_stage6"))
        # Stage 6's tables are stored at 6 significant figures
        # (float_format="%.6g"), so an EXACT comparison is impossible by
        # construction: a value of magnitude ~1 can differ by up to 5e-6 from
        # rounding alone, a p-value by 5e-7, an I2 of magnitude ~100 by 5e-5.
        # Those are precisely the three maxima observed. The check is therefore
        # made RELATIVE to the stored magnitude.
        scale = np.maximum(np.abs(j.fe_log2FC_stage6), 1e-12)
        checks.append(dict(
            method=method, model=model, n_genes=len(j),
            max_abs_diff_log2FC=float(np.nanmax(np.abs(j.fe_log2FC_loo - j.fe_log2FC_stage6))),
            max_rel_diff_log2FC=float(np.nanmax(
                np.abs(j.fe_log2FC_loo - j.fe_log2FC_stage6) / scale)),
            max_abs_diff_p=float(np.nanmax(np.abs(j.fe_p_loo - j.fe_p_stage6))),
            max_abs_diff_I2=float(np.nanmax(np.abs(j.het_I2_loo - j.het_I2_stage6))),
            stored_precision="6 significant figures"))
    chk = pd.DataFrame(checks)
    chk.to_csv(OUT / "loo_agreement_with_stage6.csv", index=False)
    print("Agreement of the vectorised full-cohort arm with committed Stage 6:")
    print(chk.to_string(index=False))
    # 1e-5 relative: comfortably above the 6-significant-figure storage bound,
    # far below any difference that would indicate a real disagreement.
    worst = float(np.nanmax(chk.max_rel_diff_log2FC)) if len(chk) else np.nan
    if np.isfinite(worst) and worst > 1e-5:
        print("\nFAIL: vectorised synthesis disagrees with Stage 6 by a relative "
              f"{worst:.3g}, more than storage rounding explains")
        return 1
    print(f"  max RELATIVE deviation {worst:.3g}, within the 6-significant-figure")
    print("  precision at which Stage 6's tables are stored. The vectorised")
    print("  synthesis reproduces the validated implementation.\n")

    # ---- leave-one-cohort-out --------------------------------------------
    loo_rows, summary = [], []
    for drop in WHOLE_BLOOD:
        keep = [c for c in WHOLE_BLOOD if c != drop]
        for method, model in combos:
            f = full[(method, model)]
            r = analyse(long, keep, track_map, method, model)
            if f is None or r is None:
                continue
            j = f.merge(r, on="canonical_id", suffixes=("_full", "_loo"))
            j["dropped_cohort"] = drop
            j["method"] = method
            j["model"] = model
            loo_rows.append(j[[
                "canonical_id", "track_full", "dropped_cohort", "method", "model",
                "k_full", "k_loo", "fe_log2FC_full", "fe_log2FC_loo",
                "fe_se_full", "fe_se_loo", "fe_p_full", "fe_p_loo",
                "padj_fe_stratum_full", "padj_fe_stratum_loo",
                "het_I2_full", "het_I2_loo",
                "concordance_full", "concordance_loo"]])
            sig_f = j.padj_fe_stratum_full < ALPHA
            sig_l = j.padj_fe_stratum_loo < ALPHA
            rho = stats.spearmanr(j.fe_p_full, j.fe_p_loo, nan_policy="omit").statistic
            a, b = set(j.canonical_id[sig_f]), set(j.canonical_id[sig_l])
            summary.append(dict(
                dropped_cohort=drop, method=method, model=model,
                n_genes=len(j), n_sig_full=int(sig_f.sum()),
                n_sig_loo=int(sig_l.sum()),
                n_lost=int((sig_f & ~sig_l).sum()),
                n_gained=int((~sig_f & sig_l).sum()),
                jaccard_candidates=(len(a & b) / len(a | b)) if (a | b) else np.nan,
                spearman_rank_p=float(rho),
                pct_sign_change=100 * float((np.sign(j.fe_log2FC_full)
                                             != np.sign(j.fe_log2FC_loo)).mean()),
                median_abs_rel_effect_change=float(np.nanmedian(
                    np.abs(j.fe_log2FC_loo - j.fe_log2FC_full)
                    / np.abs(j.fe_log2FC_full).replace(0, np.nan))),
                median_I2_change=float(np.nanmedian(j.het_I2_loo - j.het_I2_full))))
    loo = pd.concat(loo_rows, ignore_index=True)
    loo.to_csv(OUT / "leave_one_out_full.csv.gz", index=False)
    summ = pd.DataFrame(summary)
    summ.to_csv(OUT / "leave_one_out_summary.csv", index=False)

    print("Leave-one-cohort-out summary (unadjusted model):")
    s = summ[summ.model.eq("unadj")]
    print(s[["dropped_cohort", "method", "n_sig_full", "n_sig_loo", "n_lost",
             "n_gained", "jaccard_candidates", "spearman_rank_p",
             "pct_sign_change"]].to_string(index=False))

    # ---- stability classification ----------------------------------------
    cls_rows = []
    for (cid, method, model), g in loo.groupby(["canonical_id", "method", "model"]):
        sig_full = bool((g.padj_fe_stratum_full < ALPHA).iloc[0])
        n_loo_sig = int((g.padj_fe_stratum_loo < ALPHA).sum())
        n_loo = len(g)
        sign_change = bool((np.sign(g.fe_log2FC_full) != np.sign(g.fe_log2FC_loo)).any())
        base = float(g.fe_log2FC_full.iloc[0])
        within = bool(np.all(np.abs(g.fe_log2FC_loo - base)
                             <= EFFECT_TOLERANCE * abs(base))) if base != 0 else False
        # A gene that falls below the 3-cohort minimum once a CONTRIBUTING
        # cohort is removed simply disappears from that leave-one-out analysis,
        # so fewer than 7 rows reach here. Such a gene has not been shown
        # stable - it was never tested against the removals that matter, and
        # the design document calls that inconclusive ("fewer than 3
        # contributing cohorts after removal"). Without this check a 3-cohort
        # gene evaluated in only the 4 harmless removals would be scored
        # "highly stable" on 4 of 7, which is the opposite of the truth.
        reason = ""
        if not sig_full:
            cls, reason = "inconclusive", "not significant in the full analysis"
        elif n_loo < len(WHOLE_BLOOD):
            cls = "inconclusive"
            reason = (f"evaluable in only {n_loo} of {len(WHOLE_BLOOD)} "
                      f"leave-one-out analyses: removing a contributing cohort "
                      f"drops it below the {MIN_COHORTS}-cohort minimum, so "
                      f"cohort-dependence cannot be assessed")
        elif n_loo_sig == n_loo and not sign_change and within:
            cls = "highly stable"
        elif n_loo_sig >= MIN_LOO_SIGNIFICANT and not sign_change:
            cls = "moderately stable"
        else:
            cls = "cohort-dependent"
            reason = (f"significant in only {n_loo_sig} of {n_loo} removals"
                      + ("; sign change" if sign_change else ""))
        cls_rows.append(dict(
            canonical_id=cid, track=g.track_full.iloc[0], method=method, model=model,
            k_full=int(g.k_full.iloc[0]), fe_log2FC_full=base,
            padj_full=float(g.padj_fe_stratum_full.iloc[0]),
            n_loo_analyses=n_loo, n_loo_significant=n_loo_sig,
            any_sign_change=sign_change, effect_within_tolerance=within,
            max_abs_rel_effect_change=float(np.nanmax(
                np.abs(g.fe_log2FC_loo - base) / abs(base))) if base != 0 else np.nan,
            most_influential_cohort=str(g.loc[
                (g.fe_log2FC_loo - base).abs().idxmax(), "dropped_cohort"]),
            stability_class=cls, classification_reason=reason))
    cls = pd.DataFrame(cls_rows)
    cls.to_csv(OUT / "stability_classification.csv.gz", index=False)

    print("\nStability of genes significant in the full analysis "
          "(unadjusted model):")
    sg = cls[cls.model.eq("unadj") & cls.stability_class.ne("inconclusive")]
    print(sg.groupby(["track", "stability_class"]).size()
          .unstack(fill_value=0).to_string())

    # ---- tracked candidates ----------------------------------------------
    tr = cls[cls.canonical_id.isin(TRACKED)].copy()
    tr.to_csv(OUT / "candidate_stability.csv", index=False)
    print("\nTracked candidates (best method per gene, unadjusted model):")
    t = tr[tr.model.eq("unadj")]
    for g in TRACKED:
        d = t[t.canonical_id.eq(g)]
        if d.empty:
            print(f"  {g:<12} not evaluable in the whole-blood analysis")
            continue
        b = d.loc[d.padj_full.idxmin()]
        print(f"  {g:<12} k={b.k_full} fe={b.fe_log2FC_full:+.3f} "
              f"padj={b.padj_full:.3g}  LOO-sig {b.n_loo_significant}/7  "
              f"{b.stability_class}  (most influential: {b.most_influential_cohort})")

    print(f"\nwrote -> {OUT}/leave_one_out_summary.csv, "
          f"stability_classification.csv.gz, candidate_stability.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
