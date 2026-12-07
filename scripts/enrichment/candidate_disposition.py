#!/usr/bin/env python3
"""
candidate_disposition.py — the original manuscript's candidates, reassessed (table 10).

WHAT THIS IS FOR. The manuscript put forward ten candidates. Stages 3, 6 and 7
each changed what can be said about them, and Stage 8 adds the enrichment and
external-evidence columns. This table is the single place where each one gets a
verdict. **No candidate is removed**, including the two that Stage 6 showed were
artefacts, because a reader of the original paper needs to find every one of
them here.

THE DISPOSITION IS COMPUTED, NOT ASSIGNED BY HAND. The vocabulary was fixed in
docs/stage8_design.md §6 before any Stage 8 result existed, and the rules below
are applied in a fixed precedence with the firing rule recorded in
`disposition_rule` on every row. That way the verdict can be checked against the
evidence columns rather than taken on trust, and changing a threshold cannot
quietly re-label a candidate.

THE ONE THING A DISPOSITION DOES NOT MEAN. "Retained as exploratory" is not
"validated". Nothing in this project reached leave-one-cohort-out stability in
the lncRNA track, and no candidate has independent experimental confirmation in
whole blood.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import gene_sets as G  # noqa: E402

RESULTS = Path("results/revised")
META = RESULTS / "meta_analysis"
STAGE7 = RESULTS / "stage7"
ANNOTATION = RESULTS / "annotation"
OUT = RESULTS / "stage8"

#: The closed vocabulary, fixed in the design document.
D_EXPLORATORY = "retained as exploratory"
D_QUALIFIED = "retained with major qualification"
D_NOT_REPLICATED = "not independently replicated"
D_NOT_EVALUABLE = "not evaluable"
D_ARTEFACT = "identifier artefact"
D_NO_ANNOTATION = "excluded - insufficient annotation"
VOCABULARY = frozenset({D_EXPLORATORY, D_QUALIFIED, D_NOT_REPLICATED,
                        D_NOT_EVALUABLE, D_ARTEFACT, D_NO_ANNOTATION})

#: Minimum whole-blood cohorts for a cross-cohort claim to be possible at all
#: (the Stage 6 track-eligibility rule, reused unchanged).
MIN_COHORTS = 3


def decide(r: pd.Series) -> tuple[str, str]:
    """Disposition for one candidate, with the rule that produced it.

    Precedence is fixed: an identifier problem outranks an evaluability
    problem, which outranks any statistical verdict. A candidate can only be
    called "not replicated" if it was actually evaluable.
    """
    if not r.identifier_valid:
        return D_ARTEFACT, "R1: identifier does not resolve to a current gene"
    if r.n_gencode_records == 0:
        return (D_NO_ANNOTATION,
                "R2: no GENCODE v44 record, so biotype and locus are unknown")
    if r.merged_into_other_gene:
        return (D_ARTEFACT,
                "R3: a symbol-vintage split; its statistics belonged to a "
                "different, merged gene")
    if int(r.measured_n_whole_blood_cohorts) < MIN_COHORTS:
        return (D_NOT_EVALUABLE,
                f"R4: measured in {int(r.measured_n_whole_blood_cohorts)} of 7 "
                f"whole-blood cohorts, below the {MIN_COHORTS}-cohort minimum")
    if r.stage7_stability_class == "moderately stable":
        return (D_EXPLORATORY,
                "R5: significant in the revised meta-analysis and in >= 5 of 7 "
                "leave-one-cohort-out analyses")
    if r.significant_revised and r.stage7_stability_class == "cohort-dependent":
        return (D_QUALIFIED,
                "R6: significant in the revised meta-analysis but significant in "
                f"only {r.stage7_loo_significant} leave-one-out analyses")
    if r.significant_revised:
        return (D_QUALIFIED,
                "R7: significant in the revised meta-analysis; leave-one-out "
                f"class '{r.stage7_stability_class}'")
    return (D_NOT_REPLICATED,
            "R8: evaluable in the revised whole-blood meta-analysis and not "
            "significant there")


def build() -> pd.DataFrame:
    disp6 = pd.read_csv(META / "candidate_disposition.csv")
    coverage = pd.read_csv(META / "gene_cohort_coverage.csv.gz").set_index("canonical_id")
    cls = pd.read_csv(STAGE7 / "stability_classification.csv.gz")
    genes = pd.read_csv(ANNOTATION / "gene_annotation_v44.csv.gz")
    sym = pd.read_csv(ANNOTATION / "symbol_annotation_v44.csv.gz")
    meta_a = G.load_meta_a()
    meta_b = pd.read_csv(META / "meta_B_lncRNA.csv.gz")

    roll_path = OUT / "external_evidence_rollup.csv"
    rollup = (pd.read_csv(roll_path).set_index("gene") if roll_path.exists()
              else None)
    enr_path = OUT / "enrichment_all_results.csv.gz"
    enr = pd.read_csv(enr_path) if enr_path.exists() else pd.DataFrame()

    rows = []
    for _, c in disp6.iterrows():
        cand, canon = c.original_candidate, c.canonical_id
        row = {
            "original_candidate": cand,
            "original_rank": c.original_rank,
            "original_biotype": c.original_biotype,
            "original_pvalue": c.original_pvalue,
            "original_padj": c.original_padj,
            "canonical_id": canon,
            "mapping_status": c.mapping_status,
            "stage6_disposition": c.disposition,
        }

        # --- identifier and annotation ---------------------------------------
        row["identifier_valid"] = bool(isinstance(canon, str) and canon)
        rec = genes[(genes.gene_symbol == canon) | (genes.gene_id == canon)]
        row["n_gencode_records"] = int(len(rec))
        s = sym[sym.gene_symbol == canon]
        row["biotype_v44"] = (";".join(sorted(set(rec.gene_biotype))) if len(rec)
                              else "")
        row["coarse_class_v44"] = (s.coarse_class.iloc[0] if len(s) else "")
        row["biotype_ambiguous"] = bool(s.biotype_ambiguous.any()) if len(s) else False
        row["unique_biological_gene"] = bool(
            len(rec) <= 1 and not row["biotype_ambiguous"])
        row["merged_into_other_gene"] = bool(
            isinstance(canon, str) and canon != cand)
        row["survives_harmonisation"] = bool(
            c.mapping_status in ("current_symbol", "symbol_harmonised"))

        # --- measurability ---------------------------------------------------
        if isinstance(canon, str) and canon in coverage.index:
            cv = coverage.loc[canon]
            row["measured_n_cohorts"] = int(cv.n_cohorts_measured)
            row["measured_n_whole_blood_cohorts"] = int(
                cv.n_whole_blood_cohorts_measured)
        else:
            row["measured_n_cohorts"] = 0
            row["measured_n_whole_blood_cohorts"] = 0

        # --- revised meta-analysis -------------------------------------------
        hit = pd.concat([
            meta_a[meta_a.canonical_id.eq(canon) & meta_a.model.eq(G.PRIMARY_MODEL)],
            meta_b[meta_b.canonical_id.eq(canon) & meta_b.model.eq(G.PRIMARY_MODEL)],
        ], ignore_index=True) if isinstance(canon, str) else pd.DataFrame()
        if len(hit):
            best = hit.loc[hit[G.SIG_COLUMN].idxmin()]
            row["revised_best_method"] = best.method
            row["revised_k_cohorts"] = int(best.n_cohorts_contributing)
            row["revised_fe_log2FC"] = float(best.fe_log2FC)
            row["revised_padj"] = float(best[G.SIG_COLUMN])
            row["significant_revised"] = bool(best[G.SIG_COLUMN] < G.ALPHA)
            row["directional_concordance"] = float(best.concordance)
            row["concordance_p"] = float(best.concordance_p_prespecified)
            row["heterogeneity_I2"] = float(best.het_I2)
            row["directionally_consistent"] = bool(best.concordance >= 1.0)
        else:
            row.update({"revised_best_method": "", "revised_k_cohorts": 0,
                        "revised_fe_log2FC": pd.NA, "revised_padj": pd.NA,
                        "significant_revised": False,
                        "directional_concordance": pd.NA,
                        "concordance_p": pd.NA, "heterogeneity_I2": pd.NA,
                        "directionally_consistent": False})

        # --- leave-one-cohort-out --------------------------------------------
        st = cls[cls.canonical_id.eq(canon) & cls.model.eq(G.PRIMARY_MODEL)] \
            if isinstance(canon, str) else pd.DataFrame()
        if len(st):
            b = st.loc[st.padj_full.idxmin()]
            row["stage7_stability_class"] = b.stability_class
            row["stage7_loo_significant"] = (
                f"{int(b.n_loo_significant)}/{int(b.n_loo_analyses)}")
            row["stage7_most_influential_cohort"] = b.most_influential_cohort
        else:
            row["stage7_stability_class"] = "not evaluated"
            row["stage7_loo_significant"] = ""
            row["stage7_most_influential_cohort"] = ""

        # --- external evidence (Stage 8, retrieved only) ----------------------
        if rollup is not None and canon in rollup.index:
            rr = rollup.loc[canon]
            # Three distinct states, never collapsed: a curated reading of a
            # retrieved paper; records retrieved but no curated claim made; and
            # nothing retrieved at all. Reporting the middle state as "yes"
            # would overstate the evidence.
            row["independent_functional_evidence"] = {
                "curated": "yes - curated, see table 11",
                "retrieved_not_curated":
                    "literature exists, but no whole-blood T2D association "
                    "retrieved",
                "none_retrieved": "none retrieved",
            }.get(str(rr.evidence_status), str(rr.evidence_status))
            row["external_evidence_status"] = rr.evidence_status
            row["external_evidence_detail"] = rr.functional_evidence
            row["tissue_expression_evidence"] = rr.tissue_expression_evidence
        else:
            row["independent_functional_evidence"] = "not assessed"
            row["external_evidence_status"] = "not_assessed"
            row["external_evidence_detail"] = ""
            row["tissue_expression_evidence"] = "not assessed"

        # --- enrichment connection -------------------------------------------
        # A candidate is only credited with an enrichment connection if it is
        # one of the input genes of a term that actually survived correction.
        conn = ""
        if len(enr) and isinstance(canon, str):
            sig = enr[enr.significant.eq(True) & enr.background.eq("B1")]
            mine = sig[sig.input_genes.fillna("").str.split(";").apply(
                lambda xs: canon in xs)]
            if len(mine):
                terms = mine.drop_duplicates("term_id").head(4)
                conn = "; ".join(f"{t.database}:{t.term_name} "
                                 f"(BH {t.p_adj_BH:.3g}, set {t.gene_set})"
                                 for _, t in terms.iterrows())
        row["enrichment_connection"] = conn or (
            "none - not a member of any term surviving correction")

        rows.append(row)

    df = pd.DataFrame(rows)
    decided = [decide(r) for _, r in df.iterrows()]
    df["disposition"] = [d for d, _ in decided]
    df["disposition_rule"] = [r for _, r in decided]

    bad = set(df.disposition) - VOCABULARY
    if bad:
        raise AssertionError(f"disposition outside the fixed vocabulary: {bad}")
    if len(df) != len(G.ORIGINAL_CANDIDATES):
        raise AssertionError(
            f"expected {len(G.ORIGINAL_CANDIDATES)} candidates, got {len(df)}")
    return df


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    df = build()
    df.to_csv(OUT / "table_10_candidate_disposition.csv", index=False)
    cols = ["original_candidate", "canonical_id", "coarse_class_v44",
            "measured_n_whole_blood_cohorts", "significant_revised",
            "stage7_loo_significant", "stage7_stability_class",
            "independent_functional_evidence", "disposition"]
    print(df[cols].to_string(index=False))
    print("\ndisposition counts:")
    print(df.disposition.value_counts().to_string())
    print(f"\nwrote -> {OUT}/table_10_candidate_disposition.csv "
          f"({len(df)} candidates, {len(df.columns)} columns)")


if __name__ == "__main__":
    main()
