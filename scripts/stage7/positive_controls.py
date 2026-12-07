#!/usr/bin/env python3
"""
positive_controls.py — Stage 7 part 1: can the framework recover known signals?

Four tiers, fixed in docs/stage7_design.md BEFORE any value here was looked at,
and deliberately NOT interchangeable:

  PC-T  technical / machinery control  - sex-differential genes
  PC-B  biological T2D control         - neutrophil granule genes (whole blood)
  PC-G  biological T2D control         - TXNIP (evidence is PBMC: mismatch)
  PC-X  tissue control                 - haemoglobin / erythroid genes

This project's own candidates (GABPB1-AS1, ZBED3, ...) are NOT controls. They
are outputs of the analysis under test; using them to validate that analysis
would be circular. They appear in Stage 7 only in the leave-one-out section.

PC-T runs through the SAME synthesis code as every T2D result (meta_core), on
the sex contrast computed by sex_contrast_de.R. That is the point: if the
machinery cannot recover the largest unambiguous expression difference in human
blood, no T2D result from it can be trusted.

Usage:  python3 scripts/stage7/positive_controls.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "meta_analysis"))
from meta_core import (benjamini_hochberg, directional_concordance,  # noqa: E402
                       fixed_effect, heterogeneity, se_from_stat)

META = Path("results/revised/meta_analysis")
OUT = Path("results/revised/stage7")
WHOLE_BLOOD = ["GSE221521", "GSE280402", "GSE154881", "GSE153315",
               "GSE184050", "GSE181143", "GSE114192"]

# --------------------------------------------------------------------------
# The control sets. Fixed in the design document before inspection.
# --------------------------------------------------------------------------
CONTROLS = {
    "PC-T_sex_female_high": dict(
        tier="technical (machinery)", genes=["XIST"],
        expected_direction="+1 in female vs male",
        rationale="X-inactivation escape; the canonical female-high transcript",
        evidence="Established human biology; independent of any T2D dataset",
        tissue="all tissues incl. whole blood"),
    "PC-T_sex_male_high": dict(
        tier="technical (machinery)",
        genes=["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y",
               "TXLNGY", "NLGN4Y"],
        expected_direction="-1 in female vs male (Y-linked: male-only)",
        rationale="Y-chromosome genes; expressed essentially only in males",
        evidence="Established human biology; independent of any T2D dataset",
        tissue="all tissues incl. whole blood"),
    "PC-B_neutrophil_granule": dict(
        tier="biological T2D (whole blood)",
        genes=["DEFA1", "DEFA1B", "DEFA3", "DEFA4", "ELANE", "MPO", "LTF",
               "CAMP", "LCN2", "CEACAM8", "BPI", "CTSG", "PRTN3", "OLFM4",
               "MMP8", "MMP9"],
        expected_direction="not independently established (measured, not assumed)",
        rationale=("IMI-DIRECT found the whole-blood co-expression module most "
                   "strongly associated with T2D status is one of neutrophil "
                   "granule proteins"),
        evidence=("Gudmundsdottir et al., Genome Medicine 2020, "
                  "doi:10.1186/s13073-020-00806-6, PMID 33261667; "
                  "2,916 participants (789 T2D), whole blood"),
        tissue="whole blood"),
    "PC-G_TXNIP": dict(
        tier="biological T2D (PBMC evidence; tissue mismatch)",
        genes=["TXNIP"],
        expected_direction="+1 (up in T2D)",
        rationale=("Glucose-induced via a carbohydrate-response element; "
                   "reported increased in T2D immune cells and correlated with "
                   "blood glucose"),
        evidence=("Szpigel et al., Diabetologia 2018, "
                  "doi:10.1007/s00125-017-4462-5, PMID 28988346; PBMC"),
        tissue="PBMC (NOT whole blood - disclosed mismatch)"),
    "PC-X_erythroid": dict(
        tier="tissue control",
        genes=["HBB", "HBA1", "HBA2", "ALAS2", "SLC4A1"],
        expected_direction="far higher in whole blood than in PBMC",
        rationale=("Erythroid transcripts dominate whole blood and are depleted "
                   "from PBMC preparations"),
        evidence="Established blood biology; validates the tissue decision itself",
        tissue="whole blood vs PBMC"),
}


def synth(df: pd.DataFrame, beta_col="log2FC", se_col="se") -> dict:
    b = df[beta_col].to_numpy(float)
    s = df[se_col].to_numpy(float)
    fe = fixed_effect(b, s)
    het = heterogeneity(b, s)
    dc = directional_concordance(b)
    return dict(k=fe["k"], fe_log2FC=fe["beta"], fe_se=fe["se"],
                fe_ci_low=fe["ci_low"], fe_ci_high=fe["ci_high"], fe_p=fe["p"],
                het_I2=het["I2"], concordance=dc["concordance"],
                n_pos=dc["n_pos"], n_neg=dc["n_neg"],
                concordance_p_posthoc=dc["p_posthoc"])


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    cov = pd.read_csv(META / "gene_cohort_coverage.csv.gz")
    cov_idx = cov.set_index("canonical_id")

    # ---------------- selection + evidence table (Part 2.2) ----------------
    sel = []
    for cid, c in CONTROLS.items():
        for g in c["genes"]:
            row = cov_idx.loc[g] if g in cov_idx.index else None
            sel.append(dict(
                control_set=cid, tier=c["tier"], gene=g,
                current_symbol=(row["canonical_symbol"] if row is not None else ""),
                biotype=(row["biotype"] if row is not None else "NOT MEASURED"),
                coarse_class=(row["coarse_class"] if row is not None else ""),
                measurable_n_cohorts=(int(row["n_cohorts_measured"]) if row is not None else 0),
                measurable_n_whole_blood=(int(row["n_whole_blood_cohorts_measured"])
                                          if row is not None else 0),
                cohorts_measuring=(row["cohorts"] if row is not None else ""),
                technically_suitable=("yes" if row is not None
                                      and int(row["n_whole_blood_cohorts_measured"]) >= 3
                                      else "no - below the 3-cohort threshold"),
                expected_direction=c["expected_direction"],
                rationale=c["rationale"], evidence_source=c["evidence"],
                tissue=c["tissue"]))
    sel = pd.DataFrame(sel)
    sel.to_csv(OUT / "positive_control_selection.csv", index=False)
    print("Positive-control selection (measurability in the whole-blood set):")
    for cid in CONTROLS:
        s = sel[sel.control_set == cid]
        ok = int((s.technically_suitable == "yes").sum())
        print(f"  {cid:<28} {len(s):>2} genes, {ok:>2} evaluable "
              f"(>=3 whole-blood cohorts)")

    # ---------------- PC-T: the machinery control --------------------------
    sex_path = OUT / "sex_contrast_de.csv.gz"
    pct_rows = []
    if sex_path.exists():
        sx = pd.read_csv(sex_path)
        sx["se"] = se_from_stat(sx.log2FC.to_numpy(float),
                                sx.stat.to_numpy(float), "welch_t")
        sex_genes = (CONTROLS["PC-T_sex_female_high"]["genes"]
                     + CONTROLS["PC-T_sex_male_high"]["genes"])
        # BH family: all genes tested in the sex contrast, per cohort, exactly
        # as Stage 2 corrects within a cohort.
        for g in sex_genes:
            d = sx[sx.gene.eq(g) & np.isfinite(sx.log2FC) & np.isfinite(sx.se)]
            if d.empty:
                pct_rows.append(dict(gene=g, k=0, note="not measured in any "
                                                       "cohort with sex metadata"))
                continue
            r = synth(d)
            r["gene"] = g
            r["cohorts"] = ";".join(sorted(d.cohort))
            r["min_cohort_padj"] = float(np.nanmin(d.padj))
            r["expected"] = ("female-high" if g == "XIST" else "male-high (Y-linked)")
            pct_rows.append(r)
        pct = pd.DataFrame(pct_rows)
        pct.to_csv(OUT / "pc_T_sex_machinery_control.csv", index=False)
        print("\nPC-T technical control - sex contrast through the same synthesis:")
        for _, r in pct.iterrows():
            if r.get("k", 0) in (0, np.nan) or not np.isfinite(r.get("k", np.nan)):
                print(f"  {r.gene:<10} {r.get('note','')}")
                continue
            print(f"  {r.gene:<10} k={int(r.k)} fe={r.fe_log2FC:+7.3f} "
                  f"[{r.fe_ci_low:+6.3f},{r.fe_ci_high:+6.3f}] p={r.fe_p:.2e} "
                  f"I2={r.het_I2:5.1f}% conc={r.concordance:.2f}  ({r.expected})")
    else:
        print("\nPC-T SKIPPED: sex_contrast_de.csv.gz not found")

    # ---------------- PC-B / PC-G: T2D controls ----------------------------
    comb = pd.read_csv(META / "meta_C_combined.csv.gz")
    t2d_rows = []
    for cid in ("PC-B_neutrophil_granule", "PC-G_TXNIP"):
        for g in CONTROLS[cid]["genes"]:
            d = comb[comb.canonical_id.eq(g)]
            if d.empty:
                t2d_rows.append(dict(control_set=cid, gene=g, method="", model="",
                                     evaluable=False,
                                     note="not evaluable: fewer than 3 whole-blood "
                                          "cohorts measure it"))
                continue
            for _, r in d.iterrows():
                t2d_rows.append(dict(
                    control_set=cid, gene=g, method=r.method, model=r.model,
                    evaluable=True, k=int(r.n_cohorts_contributing),
                    fe_log2FC=r.fe_log2FC, fe_ci_low=r.fe_ci_low,
                    fe_ci_high=r.fe_ci_high, fe_p=r.fe_p,
                    padj_fe_stratum=r.padj_fe_stratum,
                    padj_fe_global=r.padj_fe_global,
                    concordance=r.concordance,
                    concordance_p_posthoc=r.concordance_p_posthoc,
                    het_I2=r.het_I2, note=""))
    t2d = pd.DataFrame(t2d_rows)
    t2d.to_csv(OUT / "pc_T2D_control_results.csv", index=False)

    print("\nPC-B / PC-G biological T2D controls (unadjusted model, best method "
          "per gene):")
    ev = t2d[t2d.evaluable.eq(True) & t2d.model.eq("unadj")]
    for cid in ("PC-B_neutrophil_granule", "PC-G_TXNIP"):
        s = ev[ev.control_set.eq(cid)]
        genes = CONTROLS[cid]["genes"]
        miss = [g for g in genes if g not in set(s.gene)]
        print(f"  {cid}: {s.gene.nunique()}/{len(genes)} evaluable"
              + (f"; not evaluable: {', '.join(miss)}" if miss else ""))
        for g in sorted(s.gene.unique()):
            d = s[s.gene.eq(g)]
            b = d.loc[d.fe_p.idxmin()]
            flag = "SIG" if b.padj_fe_stratum < 0.05 else "   "
            print(f"    {flag} {g:<9} k={int(b.k)} fe={b.fe_log2FC:+6.3f} "
                  f"p={b.fe_p:.3g} padj={b.padj_fe_stratum:.3g} "
                  f"I2={b.het_I2:5.1f}% conc={b.concordance:.2f}")

    # Set-level test for PC-B: do the evaluable members shift together more
    # than chance? Direction is NOT assumed - it is read off the data and
    # reported, because the external source does not state a sign.
    setrows = []
    for method in sorted(ev.method.unique()):
        s = ev[ev.control_set.eq("PC-B_neutrophil_granule") & ev.method.eq(method)]
        if s.empty:
            continue
        b = s.groupby("gene").fe_log2FC.first().to_numpy(float)
        dc = directional_concordance(b)
        # Background: the same statistic over all genes this method tested.
        bg = comb[comb.method.eq(method) & comb.model.eq("unadj")]
        bg_pos = float((bg.fe_log2FC > 0).mean())
        setrows.append(dict(
            method=method, n_genes=len(b), n_pos=dc["n_pos"], n_neg=dc["n_neg"],
            set_concordance=dc["concordance"],
            dominant_direction=("up in T2D" if dc["major_direction"] > 0
                                else "down in T2D"),
            set_p_posthoc=dc["p_posthoc"],
            background_frac_positive=bg_pos,
            mean_fe_log2FC=float(np.nanmean(b)),
            note=("direction measured, not assumed: the external source names "
                  "the association but not its sign")))
    setdf = pd.DataFrame(setrows)

    # THE DEPENDENCE CONTROL. The naive binomial p above assumes the set's
    # genes are independent. Neutrophil granule genes are co-expressed, so they
    # are not: 14 correlated genes moving together is far less surprising than
    # 14 independent ones, and quoting 1e-4 as if they were independent would
    # overstate the result. A matched random gene set of the same size, scored
    # the same way, gives the rate at which this degree of agreement arises
    # from the data's own structure. It still does not fully account for
    # co-expression - random sets are LESS correlated than a real module, so
    # this control is itself optimistic, and that is stated with the number.
    rng = np.random.default_rng(20261113)
    ctrl_rows = []
    for method in sorted(ev.method.unique()):
        s = ev[ev.control_set.eq("PC-B_neutrophil_granule") & ev.method.eq(method)]
        if s.empty:
            continue
        n = int(s.gene.nunique())
        bg = comb[comb.method.eq(method) & comb.model.eq("unadj")]
        vals = bg.fe_log2FC.to_numpy(float)
        vals = vals[np.isfinite(vals)]
        hits = 0
        draws = 2000
        for _ in range(draws):
            pick = vals[rng.choice(len(vals), size=n, replace=False)]
            d = directional_concordance(pick)
            if d["concordance"] >= 1.0:
                hits += 1
        ctrl_rows.append(dict(
            method=method, set_size=n, n_random_draws=draws,
            random_sets_with_perfect_agreement=hits,
            empirical_p_vs_random_sets=(1 + hits) / (1 + draws),
            caveat=("random sets are less correlated than a real co-expression "
                    "module, so this empirical p is optimistic; the coordinated "
                    "shift is the finding, not the exact p-value")))
    if ctrl_rows:
        setdf = setdf.merge(pd.DataFrame(ctrl_rows), on="method", how="left")
    setdf.to_csv(OUT / "pc_B_set_level.csv", index=False)
    if len(setdf):
        print("\nPC-B set-level coordinated shift (direction measured, not assumed):")
        print(setdf[["method", "n_genes", "n_pos", "n_neg", "set_concordance",
                     "dominant_direction", "set_p_posthoc",
                     "background_frac_positive"]].to_string(index=False))

    # ---------------- PC-X: the tissue control -----------------------------
    long = pd.read_csv(META / "de_long.csv.gz")
    xrows = []
    for g in CONTROLS["PC-X_erythroid"]["genes"]:
        d = long[long.canonical_id.eq(g) & long.model.eq("unadj")
                 & np.isfinite(long.log2FC)]
        if d.empty:
            xrows.append(dict(gene=g, note="not measured"))
            continue
        wb = d[d.tissue.eq("whole_blood")]
        pb = d[d.tissue.eq("PBMC")]
        xrows.append(dict(
            gene=g, n_whole_blood_cohorts=int(wb.cohort.nunique()),
            measured_in_PBMC=bool(len(pb)),
            wb_mean_abs_log2FC=float(np.nanmean(np.abs(wb.log2FC))) if len(wb) else np.nan,
            pbmc_mean_abs_log2FC=float(np.nanmean(np.abs(pb.log2FC))) if len(pb) else np.nan,
            note=""))
    pd.DataFrame(xrows).to_csv(OUT / "pc_X_tissue_control.csv", index=False)

    print(f"\nwrote -> {OUT}/positive_control_selection.csv, "
          f"pc_T_sex_machinery_control.csv, pc_T2D_control_results.csv, "
          f"pc_B_set_level.csv, pc_X_tissue_control.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
