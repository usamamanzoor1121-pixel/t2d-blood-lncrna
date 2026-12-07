#!/usr/bin/env python3
"""
original_vs_revised.py — Stage 6 step 3: what changed, and which change did it.

A single before/after table would show that the candidate list changed without
showing WHY. This reconstructs the published criterion and then applies one
change at a time, so each effect is attributable:

  V0  the original committed output (data/tables/, read-only reference)
  V1  published criterion, RAW identifiers, Stage 2's validated Welch's DE,
      all 8 cohorts            -> isolates recomputing DE
  V2  V1 + identifier harmonisation
                               -> isolates the identifier fix
  V3  V2 + whole-blood only (GSE185011 excluded as PBMC)
                               -> isolates the tissue decision
  V4  V3 + binomial replication weight in place of the linear concordance
      discount                 -> isolates the criterion change

The published criterion is Stouffer weighted-Z (sqrt n) plus
effect_score = weighted_log2FC x (2 x concordance - 1), min_studies = 3, exactly
as in 02_meta_analysis_deg.py.

Every original headline candidate is audited individually and given a stated
disposition. No candidate is dropped silently.

Usage:  python3 scripts/meta_analysis/original_vs_revised.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lib.gene_identity import GeneIdentity  # noqa: E402
from meta_core import (benjamini_hochberg, binomial_replication_weight,  # noqa: E402
                       directional_concordance, published_effect_score,
                       stouffer_weighted_z)

OUT = Path("results/revised/meta_analysis")
ORIGINAL = Path("data/tables/meta_analysis_deg_all_genes.csv")
WHOLE_BLOOD = ["GSE221521", "GSE280402", "GSE154881", "GSE153315",
               "GSE184050", "GSE181143", "GSE114192"]
ALL_COHORTS = WHOLE_BLOOD + ["GSE185011"]
MIN_STUDIES = 3

#: The manuscript's own candidate table (docs/stage3_annotation_report.md A.2).
ORIGINAL_CANDIDATES = ["EPHA2", "TPCN1", "ZBED3", "LAS1L", "TM9SF4",
                       "GABPB1-AS1", "LINC02044", "ENSG00000261799",
                       "SIGLEC17P", "H2AFY"]


def published_variant(long: pd.DataFrame, key: str, cohorts: list[str],
                      use_binomial_weight: bool) -> pd.DataFrame:
    """Apply the published criterion to one keying of one cohort set."""
    d = long[long.cohort.isin(cohorts) & np.isfinite(long.log2FC)]
    k = d.groupby(key).cohort.nunique()
    d = d[d[key].isin(k[k >= MIN_STUDIES].index)]
    rows = []
    for gene, g in d.groupby(key, sort=True):
        beta = g.log2FC.to_numpy(float)
        pub = published_effect_score(beta, g.n_total.to_numpy(float))
        st = stouffer_weighted_z(g.pvalue.to_numpy(float), beta,
                                 g.n_total.to_numpy(float))
        dc = directional_concordance(beta)
        score = (pub["weighted_log2FC"] * binomial_replication_weight(beta)
                 if use_binomial_weight else pub["effect_score"])
        rows.append(dict(gene=gene, n_studies=int(g.cohort.nunique()),
                         z_meta=st["z"], pvalue_meta=st["p"],
                         mean_log2FC=pub["weighted_log2FC"],
                         concordant_frac=pub["concordance"],
                         replication_multiplier=(binomial_replication_weight(beta)
                                                 if use_binomial_weight
                                                 else pub["multiplier"]),
                         effect_score=score,
                         concordance_p_posthoc=dc["p_posthoc"],
                         cohorts=",".join(sorted(g.cohort))))
    out = pd.DataFrame(rows)
    out["padj_meta"] = benjamini_hochberg(out.pvalue_meta.to_numpy(float))
    return out.sort_values("pvalue_meta")


def main() -> int:
    long = pd.read_csv(OUT / "de_long.csv.gz")
    # The original pipeline was Welch's t on log2 values; use Stage 2's
    # validated Welch's so the comparison isolates the framework, not the test.
    w = long[(long.method == "welch_t") & (long.model == "unadj")].copy()

    # Raw identifiers: undo canonicalisation by re-reading the identity map.
    idmap = pd.read_csv(OUT / "gene_identity_map.csv.gz")
    raw = idmap[["cohort", "original_id", "canonical_id"]]
    w = w.merge(raw, on=["cohort", "canonical_id"], how="left")
    w["raw_id"] = w.original_id.fillna(w.canonical_id)

    variants = {
        "V1_published_raw_ids_8cohorts":
            published_variant(w, "raw_id", ALL_COHORTS, False),
        "V2_harmonised_ids_8cohorts":
            published_variant(w, "canonical_id", ALL_COHORTS, False),
        "V3_harmonised_wholeblood_7cohorts":
            published_variant(w, "canonical_id", WHOLE_BLOOD, False),
        "V4_binomial_weight_wholeblood":
            published_variant(w, "canonical_id", WHOLE_BLOOD, True),
    }
    summary = []
    for name, df in variants.items():
        df.to_csv(OUT / f"criterion_{name}.csv.gz", index=False)
        summary.append({
            "variant": name,
            "n_genes": len(df),
            "n_padj_lt_0.05": int((df.padj_meta < 0.05).sum()),
            # The manuscript's own candidate threshold was an uncorrected
            # p < 0.001 with concordance >= 75%, so both are tracked.
            "n_raw_p_lt_0.001": int((df.pvalue_meta < 0.001).sum()),
            "n_raw_p_lt_0.001_and_conc_ge_0.75": int(
                ((df.pvalue_meta < 0.001) & (df.concordant_frac >= 0.75)).sum()),
            "n_3cohort_genes": int((df.n_studies == 3).sum()),
            "n_perfect_concordance": int((df.concordant_frac == 1).sum()),
            "median_abs_effect_score": float(df.effect_score.abs().median()),
        })
        print(f"  {name:<38}{len(df):>7} genes   "
              f"padj<0.05: {int((df.padj_meta < 0.05).sum())}   "
              f"raw p<0.001: {int((df.pvalue_meta < 0.001).sum())}")
    pd.DataFrame(summary).to_csv(OUT / "criterion_variant_summary.csv", index=False)

    # -- candidate disposition ------------------------------------------------
    orig = pd.read_csv(ORIGINAL)
    orig_col = "gene" if "gene" in orig.columns else orig.columns[0]
    orig = orig.rename(columns={orig_col: "gene"})
    orig_rank = orig.sort_values("padj_meta").reset_index(drop=True)
    orig_rank["original_rank"] = orig_rank.index + 1
    orig_idx = orig_rank.set_index("gene")

    gi = GeneIdentity()
    rows = []
    for cand in ORIGINAL_CANDIDATES:
        o = orig_idx.loc[cand] if cand in orig_idx.index else None
        # Which canonical gene does this candidate become, and in which cohorts?
        hits = idmap[idmap.original_id == cand]
        canon = sorted(set(hits.canonical_id)) or [cand]
        statuses = sorted(set(hits.mapping_status))
        rec = dict(
            original_candidate=cand,
            original_rank=int(o["original_rank"]) if o is not None else None,
            original_n_studies=int(o["n_studies"]) if o is not None else None,
            original_pvalue=float(o["pvalue_meta"]) if o is not None else None,
            original_padj=float(o["padj_meta"]) if o is not None else None,
            original_concordance=float(o["concordant_frac"]) if o is not None else None,
            original_biotype=(o["biotype"] if o is not None else None),
            canonical_id=";".join(canon),
            mapping_status=";".join(statuses) if statuses else "not_measured_in_stage2",
            cohorts_measuring=";".join(sorted(set(hits.cohort))),
        )
        for name, df in variants.items():
            key = canon[0]
            m = df[df.gene.eq(key)] if "gene" in df else df.iloc[0:0]
            if m.empty and cand in set(df.gene):
                m = df[df.gene.eq(cand)]
            if m.empty:
                rec[f"{name}__present"] = False
                rec[f"{name}__n_studies"] = None
                rec[f"{name}__pvalue"] = None
                rec[f"{name}__padj"] = None
                rec[f"{name}__concordance"] = None
            else:
                r = m.iloc[0]
                rec[f"{name}__present"] = True
                rec[f"{name}__n_studies"] = int(r.n_studies)
                rec[f"{name}__pvalue"] = float(r.pvalue_meta)
                rec[f"{name}__padj"] = float(r.padj_meta)
                rec[f"{name}__concordance"] = float(r.concordant_frac)
        rows.append(rec)

    disp = pd.DataFrame(rows)

    def disposition(r) -> str:
        if r["mapping_status"] == "not_measured_in_stage2":
            return ("excluded: not present in the revised Stage 2 gene universe "
                    "(did not survive edgeR::filterByExpr in any cohort)")
        if "vintage_collision_kept_separate" in str(r["mapping_status"]):
            return ("retained under its deprecated symbol: both vintages are "
                    "measured separately in at least one cohort, so merging "
                    "would combine two distinct features")
        if "symbol_harmonised" in str(r["mapping_status"]):
            return (f"merged into {r['canonical_id']} by HGNC harmonisation; "
                    "its cohort coverage and statistics change accordingly")
        if not r.get("V3_harmonised_wholeblood_7cohorts__present"):
            return ("excluded from the whole-blood analysis: fewer than 3 "
                    "whole-blood cohorts measure it once GSE185011 (PBMC) is "
                    "removed")
        return "retained, identity unchanged"

    disp["disposition"] = disp.apply(disposition, axis=1)
    disp.to_csv(OUT / "candidate_disposition.csv", index=False)

    print("\nOriginal candidate disposition:")
    for _, r in disp.iterrows():
        print(f"  {r.original_candidate:<17} rank={str(r.original_rank):<6} "
              f"{r.disposition}")

    # -- overall original vs revised ------------------------------------------
    rev = variants["V3_harmonised_wholeblood_7cohorts"]
    comp = orig_rank[["gene", "original_rank", "n_studies", "pvalue_meta",
                      "padj_meta", "concordant_frac", "mean_log2FC"]].rename(
        columns={"n_studies": "original_n_studies",
                 "pvalue_meta": "original_pvalue",
                 "padj_meta": "original_padj",
                 "concordant_frac": "original_concordance",
                 "mean_log2FC": "original_mean_log2FC"})
    comp = comp.merge(rev.rename(columns={
        "n_studies": "revised_n_studies", "pvalue_meta": "revised_pvalue",
        "padj_meta": "revised_padj", "concordant_frac": "revised_concordance",
        "mean_log2FC": "revised_mean_log2FC"})[
        ["gene", "revised_n_studies", "revised_pvalue", "revised_padj",
         "revised_concordance", "revised_mean_log2FC"]],
        on="gene", how="outer", indicator=True)
    comp["delta_n_studies"] = comp.revised_n_studies - comp.original_n_studies
    comp["delta_log2FC"] = comp.revised_mean_log2FC - comp.original_mean_log2FC
    comp["delta_concordance"] = comp.revised_concordance - comp.original_concordance
    comp["status"] = comp._merge.map({"left_only": "in original only",
                                      "right_only": "in revised only",
                                      "both": "in both"})
    comp.drop(columns="_merge").to_csv(OUT / "original_vs_revised.csv.gz", index=False)
    print("\noriginal vs revised gene sets:")
    print(comp.status.value_counts().to_string())
    print(f"\nwrote -> {OUT}/criterion_*.csv.gz, candidate_disposition.csv, "
          f"original_vs_revised.csv.gz")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
