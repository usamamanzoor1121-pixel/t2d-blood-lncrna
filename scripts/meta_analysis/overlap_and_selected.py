#!/usr/bin/env python3
"""
overlap_and_selected.py — Stage 6 step 4: review Phase 4.1, 4.3 and 4.4.

4.1  Pairwise overlap of each cohort's top-ranked gene list (Jaccard plus a
     hypergeometric test against the two cohorts' SHARED tested universe, which
     is the only honest universe for a pair that measured different genes).
     Computed for plain single-method baselines and, separately, for Stage 5's
     quality-selected signatures, so "does signature selection improve
     cross-cohort reproducibility?" gets a number rather than an opinion.

4.3  The Stouffer meta-analysis restricted to Stage 5's quality-selected
     signature genes, asking directly whether method selection rescues signal
     the genome-wide analysis missed.

4.4  A per-method table of reproducible genes and best adjusted p. If no method
     yields reproducibility, that is a stronger conclusion than any single
     method's result, and it is reported as such.

Usage:  python3 scripts/meta_analysis/overlap_and_selected.py
"""
from __future__ import annotations

import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from meta_core import (benjamini_hochberg, directional_concordance,  # noqa: E402
                       fixed_effect, hypergeometric_overlap,
                       stouffer_weighted_z)

OUT = Path("results/revised/meta_analysis")
HOBOT = Path("results/revised/hobotnica")
WHOLE_BLOOD = ["GSE221521", "GSE280402", "GSE154881", "GSE153315",
               "GSE184050", "GSE181143", "GSE114192"]
LENGTHS = [50, 100, 200, 500]
MIN_STUDIES = 3


def top_n(df: pd.DataFrame, n: int) -> set:
    """Top n canonical genes by ascending p, ties broken deterministically."""
    d = df[np.isfinite(df.pvalue)].sort_values(
        ["pvalue", "canonical_id"], kind="mergesort")
    return set(d.canonical_id.head(n))


def main() -> int:
    long = pd.read_csv(OUT / "de_long.csv.gz")
    wb = long[long.cohort.isin(WHOLE_BLOOD)].copy()

    # ---------------------------------------------------------------- 4.1 ---
    rows = []
    for (method, model), sub in wb.groupby(["method", "model"]):
        cohorts = sorted(sub.cohort.unique())
        if len(cohorts) < 2:
            rows.append(dict(comparison="baseline", method=method, model=model,
                             n_genes=np.nan, cohort_a="", cohort_b="",
                             overlap=np.nan, expected=np.nan, jaccard=np.nan,
                             p=np.nan, universe=np.nan,
                             note=f"only {len(cohorts)} whole-blood cohort(s) "
                                  f"ran this method; no pair to compare"))
            continue
        per = {c: sub[sub.cohort == c] for c in cohorts}
        tested = {c: set(per[c].canonical_id) for c in cohorts}
        for n in LENGTHS:
            tops = {c: top_n(per[c], n) for c in cohorts}
            for a, b in itertools.combinations(cohorts, 2):
                uni = tested[a] & tested[b]
                h = hypergeometric_overlap(tops[a], tops[b], uni)
                rows.append(dict(comparison="baseline", method=method,
                                 model=model, n_genes=n, cohort_a=a, cohort_b=b,
                                 overlap=h["overlap"], expected=h["expected"],
                                 jaccard=h["jaccard"], p=h["p"],
                                 universe=len(uni), note=""))
    ov = pd.DataFrame(rows)

    # Stage 5's quality-selected signatures, for the same comparison.
    sel_path = HOBOT / "selection.csv"
    if sel_path.exists():
        sel = pd.read_csv(sel_path)
        sel = sel[sel.qualified.astype(str).str.upper().eq("TRUE")
                  & sel.cohort.isin(WHOLE_BLOOD) & sel.model.eq("unadj")]
        sel_sets, sel_tested = {}, {}
        for _, r in sel.iterrows():
            sub = wb[(wb.cohort == r.cohort) & (wb.method == r.selected_method)
                     & (wb.model == "unadj")]
            if sub.empty:
                continue
            sel_sets[r.cohort] = top_n(sub, int(r.selected_length))
            sel_tested[r.cohort] = set(sub.canonical_id)
        for a, b in itertools.combinations(sorted(sel_sets), 2):
            uni = sel_tested[a] & sel_tested[b]
            h = hypergeometric_overlap(sel_sets[a], sel_sets[b], uni)
            ov.loc[len(ov)] = dict(
                comparison="stage5_quality_selected", method="selected",
                model="unadj", n_genes=np.nan, cohort_a=a, cohort_b=b,
                overlap=h["overlap"], expected=h["expected"],
                jaccard=h["jaccard"], p=h["p"], universe=len(uni),
                note="signature length differs per cohort (Stage 5 selection)")
    else:
        sel_sets = {}
        print("  [note] Stage 5 selection.csv absent; 4.1/4.3 selected-signature "
              "arms not computed")

    ov.to_csv(OUT / "overlap_jaccard.csv", index=False)
    base = ov[ov.comparison.eq("baseline") & ov.jaccard.notna()]
    qs = ov[ov.comparison.eq("stage5_quality_selected")]
    print("4.1 cross-cohort overlap of top-ranked lists")
    if len(base):
        print(f"   baseline pairs            : {len(base):>5}  "
              f"median Jaccard {base.jaccard.median():.4f}  "
              f"significant (p<0.05) {int((base.p < 0.05).sum())}")
    if len(qs):
        print(f"   Stage 5 selected pairs    : {len(qs):>5}  "
              f"median Jaccard {qs.jaccard.median():.4f}  "
              f"significant (p<0.05) {int((qs.p < 0.05).sum())}")

    # ---------------------------------------------------------------- 4.3 ---
    if sel_sets:
        union = sorted(set().union(*sel_sets.values()))
        d = wb[wb.canonical_id.isin(union) & np.isfinite(wb.log2FC)
               & wb.model.eq("unadj")]
        rows = []
        for (cid, method), g in d.groupby(["canonical_id", "method"]):
            if g.cohort.nunique() < MIN_STUDIES:
                continue
            beta = g.log2FC.to_numpy(float)
            st = stouffer_weighted_z(g.pvalue.to_numpy(float), beta,
                                     g.n_total.to_numpy(float))
            fe = fixed_effect(beta, g.se.to_numpy(float))
            dc = directional_concordance(beta)
            rows.append(dict(canonical_id=cid, method=method,
                             n_cohorts=int(g.cohort.nunique()),
                             stouffer_z=st["z"], stouffer_p=st["p"],
                             fe_log2FC=fe["beta"], fe_p=fe["p"],
                             concordance=dc["concordance"],
                             concordance_p_posthoc=dc["p_posthoc"]))
        qsel = pd.DataFrame(rows)
        if not qsel.empty:
            for m in qsel.method.unique():
                i = qsel.index[qsel.method.eq(m)]
                qsel.loc[i, "padj_stouffer"] = benjamini_hochberg(
                    qsel.loc[i, "stouffer_p"].to_numpy(float))
                qsel.loc[i, "padj_fe"] = benjamini_hochberg(
                    qsel.loc[i, "fe_p"].to_numpy(float))
                qsel.loc[i, "bh_family_size"] = len(i)
        qsel.to_csv(OUT / "quality_selected_meta.csv", index=False)
        n_sig = int((qsel.padj_stouffer < 0.05).sum()) if not qsel.empty else 0
        n_sig_fe = int((qsel.padj_fe < 0.05).sum()) if not qsel.empty else 0
        print("\n4.3 meta-analysis restricted to Stage 5 quality-selected genes")
        print(f"   union of selected signatures : {len(union)} genes")
        print(f"   testable in >= {MIN_STUDIES} cohorts  : "
              f"{0 if qsel.empty else qsel.canonical_id.nunique()} genes")
        print(f"   reaching BH < 0.05           : Stouffer {n_sig}, "
              f"fixed effect {n_sig_fe}")

        # ---- the control this number cannot be read without -----------------
        # Stage 5's signatures ARE the top-ranked genes of these same cohorts,
        # so testing them again in the same data is double-dipping, and the
        # small family makes BH permissive on top of that. A matched random
        # gene set run through the identical procedure separates the two
        # components: whatever a random set of the same size achieves is the
        # family-size effect, and the excess is the selection effect. Neither
        # is independent evidence - Stage 5's leak-free cross-cohort transfer
        # already answered that question, and it was negative.
        rng = np.random.default_rng(20261113)
        pool = sorted(set(wb[wb.model.eq("unadj")].canonical_id))
        n_draw = int(qsel.canonical_id.nunique()) if not qsel.empty else 0
        ctrl_rows = []
        if n_draw:
            wb_u = wb[wb.model.eq("unadj") & np.isfinite(wb.log2FC)]
            for method, dm in wb_u.groupby("method"):
                by_gene = {cid: g for cid, g in dm.groupby("canonical_id")}
                eligible = [c for c in pool
                            if c in by_gene and by_gene[c].cohort.nunique() >= MIN_STUDIES]
                counts = []
                for _ in range(200):          # 200 draws: enough to site the
                    pick = rng.choice(len(eligible), size=min(n_draw, len(eligible)),
                                      replace=False)
                    ps = []
                    for i in pick:
                        g = by_gene[eligible[i]]
                        ps.append(stouffer_weighted_z(
                            g.pvalue.to_numpy(float), g.log2FC.to_numpy(float),
                            g.n_total.to_numpy(float))["p"])
                    counts.append(int((benjamini_hochberg(np.array(ps)) < 0.05).sum()))
                obs = int((qsel[qsel.method.eq(method)].padj_stouffer < 0.05).sum())
                ctrl_rows.append(dict(
                    method=method, n_selected_genes=n_draw,
                    observed_n_sig_stouffer=obs,
                    random_mean_n_sig=float(np.mean(counts)),
                    random_p95_n_sig=float(np.percentile(counts, 95)),
                    random_max_n_sig=int(np.max(counts)), n_random_draws=200,
                    note="selected genes are the top-ranked genes OF THESE SAME "
                         "COHORTS; this comparison is not independent evidence"))
            ctrl = pd.DataFrame(ctrl_rows)
            ctrl.to_csv(OUT / "quality_selected_random_control.csv", index=False)
            print("\n   matched random-gene-set control (same size, same procedure):")
            print(ctrl[["method", "observed_n_sig_stouffer", "random_mean_n_sig",
                        "random_p95_n_sig"]].to_string(index=False))
            print("   NOTE: 4.3 is circular by construction - the genes were "
                  "selected\n         on these same cohorts. Stage 5's "
                  "cross-cohort transfer is the\n         leak-free test, and it "
                  "was negative.")

    # ---------------------------------------------------------------- 4.4 ---
    rows = []
    for track_file, track in (("meta_A_protein_coding.csv.gz", "A_protein_coding"),
                              ("meta_B_lncRNA.csv.gz", "B_lncRNA"),
                              ("meta_C_combined.csv.gz", "C_combined")):
        p = OUT / track_file
        if not p.exists():
            continue
        t = pd.read_csv(p)
        for (method, model), g in t.groupby(["method", "model"]):
            rows.append(dict(
                track=track, method=method, model=model, n_genes=len(g),
                best_padj_fixed_effect=float(np.nanmin(g.padj_fe_stratum)),
                n_sig_fixed_effect=int((g.padj_fe_stratum < 0.05).sum()),
                best_padj_stouffer=float(np.nanmin(g.padj_stouffer_stratum)),
                n_sig_stouffer=int((g.padj_stouffer_stratum < 0.05).sum()),
                n_perfect_concordance=int((g.concordance == 1).sum()),
                n_perfect_concordance_ge5_cohorts=int(
                    ((g.concordance == 1) & (g.n_cohorts_contributing >= 5)).sum()),
            ))
    per_method = pd.DataFrame(rows)
    per_method.to_csv(OUT / "per_method_reproducibility.csv", index=False)
    print("\n4.4 per-method reproducibility (every method reported)")
    if not per_method.empty:
        print(per_method.to_string(index=False))

    # Methods that could not be meta-analysed at all, recorded explicitly.
    impossible = []
    for method in sorted(long.method.unique()):
        n_wb = long[(long.method == method)
                    & long.cohort.isin(WHOLE_BLOOD)].cohort.nunique()
        if n_wb < MIN_STUDIES:
            impossible.append(dict(
                method=method, n_whole_blood_cohorts=n_wb,
                reason=f"only {n_wb} whole-blood cohort(s) ran this method; "
                       f"a cross-cohort meta-analysis needs at least {MIN_STUDIES}"))
    pd.DataFrame(impossible).to_csv(OUT / "methods_not_meta_analysable.csv",
                                    index=False)
    if impossible:
        print("\nMethods that could NOT be meta-analysed, with reasons:")
        for r in impossible:
            print(f"   {r['method']:<12} {r['reason']}")
    print(f"\nwrote -> {OUT}/overlap_jaccard.csv, quality_selected_meta.csv, "
          f"per_method_reproducibility.csv, methods_not_meta_analysable.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
