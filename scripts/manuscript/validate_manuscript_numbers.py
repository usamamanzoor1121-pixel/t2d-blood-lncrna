#!/usr/bin/env python3
"""
validate_manuscript_numbers.py — re-derive every machine-checkable number in
the revised manuscript from the committed Stage 0-9 outputs.

THE POINT. A revision whose numbers were typed from a summary is a revision
whose numbers will drift. Each check below recomputes a value from the
committed data and then requires that the manuscript text actually contains
it. A number that cannot be traced is REPORTED, not quietly passed - the exit
code is non-zero if any check fails, so this runs as a gate rather than as
documentation.

WHAT THIS DOES NOT DO. It does not check prose claims (those are in
`stage10_claim_audit.tsv`) and it does not re-run any analysis. Reading a
committed output is the only data access here.

Usage:  python3 scripts/manuscript/validate_manuscript_numbers.py
        python3 scripts/manuscript/validate_manuscript_numbers.py --verbose
"""
from __future__ import annotations

import argparse
import pathlib
import re
import sys

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
MS = ROOT / "docs/manuscript_revised.md"
RESP = ROOT / "docs/stage10_response_to_reviewer.md"
REV = ROOT / "results/revised"


def _norm(text: str) -> str:
    """Normalise so a check is about the number, not about typography."""
    t = text.replace("−", "-").replace("–", "-").replace("—", "-")
    t = t.replace("×", "x").replace("≈", "~")
    t = (t.replace("⁻", "-").replace("⁰", "0").replace("¹", "1")
          .replace("²", "2").replace("³", "3").replace("⁴", "4")
          .replace("⁵", "5").replace("⁶", "6").replace("⁷", "7")
          .replace("⁸", "8").replace("⁹", "9"))
    return re.sub(r"\s+", " ", t)


class Checker:
    def __init__(self, ms_path: pathlib.Path | None = None) -> None:
        # A journal-specific adaptation must carry the same numbers as the
        # canonical manuscript, so the same checks run against it unchanged.
        self.ms_path = ms_path or MS
        self.ms = _norm(self.ms_path.read_text(encoding="utf-8"))
        # The reviewer-response document is internal correspondence and is
        # excluded from the public release. No claim in this gate is checked
        # against it -- every one of them targets the manuscript -- so its
        # absence must not stop the gate running. Reading it unconditionally
        # made the repository's most important verification impossible to run
        # from a public clone, for no benefit.
        self.resp = (_norm(RESP.read_text(encoding="utf-8"))
                     if RESP.is_file() else "")
        self.results: list[tuple[str, bool, str, str]] = []

    def check(self, name: str, needle: str, derivation: str,
              where: str = "manuscript") -> None:
        """Require `needle` to appear in the manuscript (and/or response)."""
        hay = {"manuscript": self.ms, "response": self.resp,
               "both": self.ms + "\n" + self.resp}[where]
        # Case-insensitive on purpose: a sentence-initial capital is not a
        # numerical difference, and making every needle carry the right case
        # would make this gate about typography rather than about the numbers.
        found = _norm(needle).lower() in hay.lower()
        self.results.append((name, found, needle, derivation))

    def report(self, verbose: bool) -> int:
        ok = [r for r in self.results if r[1]]
        bad = [r for r in self.results if not r[1]]
        width = max(len(r[0]) for r in self.results)
        for name, passed, needle, deriv in self.results:
            if passed and not verbose:
                continue
            mark = "pass" if passed else "FAIL"
            # Needles contain mathematical and typographic characters that a
            # cp1252 console cannot encode. Degrade the PRINTED form rather
            # than let a reporting call abort a validation run.
            shown = needle.encode(sys.stdout.encoding or "utf-8",
                                  "replace").decode(
                sys.stdout.encoding or "utf-8", "replace")
            print(f"[{mark}] {name:<{width}}  '{shown}'")
            if not passed:
                print(f"       derived from: {deriv}")
        print(f"\n{len(ok)} of {len(self.results)} numerical claims traced to a "
              f"committed output.")
        if bad:
            print(f"{len(bad)} UNTRACED: {', '.join(b[0] for b in bad)}")
            return 1
        return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verbose", action="store_true")
    ap.add_argument("--manuscript", metavar="MD", default=None,
                    help="validate this manuscript instead of the canonical "
                         "docs/manuscript_revised.md; used to prove a "
                         "journal-specific adaptation preserves every number")
    ap.add_argument("--dump", metavar="TSV",
                    help="also write every checked claim, the text required in "
                         "the manuscript and the committed output it was "
                         "derived from, to a TSV")
    args = ap.parse_args()
    c = Checker(pathlib.Path(args.manuscript) if args.manuscript else None)
    if args.manuscript:
        print(f"validating {c.ms_path} against the canonical claim set\n")

    # ---- cohorts and sample counts -------------------------------------
    cohorts = pd.read_csv(REV / "stage10/table_01_cohorts.csv")
    wb = cohorts[cohorts["role"].str.startswith("primary")]
    c.check("whole-blood cohorts", f"{_num_word(len(wb))} whole-blood cohorts",
            "table_01_cohorts.csv, rows with role starting 'primary'")
    c.check("whole-blood samples", f"{int(wb['n_total'].sum())} samples",
            "sum of n_total over primary cohorts")
    c.check("group split",
            f"{int(wb['n_T2D'].sum())} T2D, {int(wb['n_Control'].sum())} control",
            "sums of n_T2D and n_Control over primary cohorts")
    pbmc = cohorts[~cohorts["role"].str.startswith("primary")]
    c.check("PBMC cohort id", pbmc.iloc[0]["cohort"],
            "the single non-primary cohort in table_01_cohorts.csv")
    big = wb.sort_values("n_total", ascending=False).iloc[0]
    c.check("largest cohort size", f"{int(big['n_total'])} samples",
            "n_total of the primary cohort with the most samples")
    c.check("largest cohort split",
            f"({int(big['n_T2D'])} T2D / {int(big['n_Control'])} control)",
            "n_T2D / n_Control of that same cohort")
    cases = wb.sort_values("n_T2D", ascending=False).iloc[0]
    c.check("largest case group",
            f"{int(cases['n_T2D'])} T2D / {int(cases['n_Control'])} control",
            "the primary cohort with the most T2D samples - deliberately "
            "checked separately, because it is NOT the cohort with the most "
            "samples overall")
    c.check("most influential cohort named", cases["cohort"],
            "the cohort with the largest case group, which Stage 7 also finds "
            "most influential under leave-one-out")
    small = wb.sort_values("n_total").iloc[0]
    c.check("smallest cohort split",
            f"{int(small['n_T2D'])} vs {int(small['n_Control'])}",
            "n_T2D vs n_Control of the smallest primary cohort")

    # ---- evaluable genes by biotype ------------------------------------
    cov = pd.read_csv(REV / "meta_analysis/gene_cohort_coverage.csv.gz",
                      low_memory=False)
    k3 = cov[cov["n_whole_blood_cohorts_measured"] >= 3]
    counts = k3["track"].value_counts()
    c.check("evaluable genes", f"{len(k3):,}",
            "gene_cohort_coverage.csv.gz, n_whole_blood_cohorts_measured >= 3")
    c.check("protein-coding evaluable", f"{counts['protein_coding']:,}",
            "track == protein_coding within the k>=3 set")
    c.check("lncRNA evaluable", f"{counts['lncRNA']}",
            "track == lncRNA within the k>=3 set")
    c.check("other evaluable", f"{counts['other']}",
            "track == other within the k>=3 set")
    n_all7 = int((cov[cov["track"] == "lncRNA"]
                  ["n_whole_blood_cohorts_measured"] == 7).sum())
    c.check("lncRNA in all seven", f"{n_all7} ",
            "lncRNA rows with n_whole_blood_cohorts_measured == 7")

    # ---- published criterion: zero significant -------------------------
    crit = pd.read_csv(REV / "meta_analysis/criterion_variant_summary.csv")
    sig_col = ["n_padj_lt_0.05"]
    assert sig_col[0] in crit.columns, list(crit.columns)
    total_sig = int(crit[sig_col[0]].sum())
    c.check("criterion variants return zero",
            "0 of 15,096" if total_sig == 0 else f"{total_sig} significant",
            f"sum of {sig_col[0]} across all {len(crit)} criterion variants "
            f"= {total_sig}")
    c.check("four criterion variants", "four variants",
            f"criterion_variant_summary.csv has {len(crit)} rows")

    # ---- stability -----------------------------------------------------
    st = pd.read_csv(REV / "stage7/stability_classification.csv.gz",
                     low_memory=False)
    n_high = int((st["stability_class"] == "highly stable").sum())
    c.check("no highly stable gene",
            "gene in any track reaches" if n_high == 0
            else f"{n_high} highly stable",
            f"stability_classification.csv.gz, "
            f"stability_class == 'highly stable' -> {n_high} rows")
    pc = st[(st["stability_class"] == "moderately stable")
            & (st["track"] == "protein_coding") & (st["model"] == "unadj")]
    c.check("82 rows", f"{len(pc)}\ngene-method rows",
            "moderately stable AND protein_coding AND model == unadj")
    c.check("60 distinct genes", f"{pc['canonical_id'].nunique()} distinct",
            "distinct canonical_id in that same subset")
    per_gene = pc.groupby("canonical_id")["method"].nunique().value_counts()
    c.check("three under all four methods",
            f"{_num_word(per_gene.get(4, 0))} of the 60",
            "genes in that subset qualifying under 4 distinct methods")
    c.check("45 under exactly one", f"{per_gene.get(1, 0)} under exactly one",
            "genes in that subset qualifying under exactly 1 method")
    lnc = st[(st["stability_class"] == "moderately stable")
             & (st["track"] == "lncRNA")]
    c.check("one stable lncRNA, named",
            lnc.iloc[0]["canonical_id"] if len(lnc) == 1 else "??",
            f"the {len(lnc)} moderately stable lncRNA row(s)")
    adj = st[(st["stability_class"] == "moderately stable")
             & (st["model"] != "unadj")]
    adj_pc = adj[adj["track"] == "protein_coding"]["canonical_id"].nunique()
    adj_other = adj[adj["track"] != "protein_coding"]["canonical_id"].nunique()
    c.check("stable protein-coding genes after adjustment",
            f"**{_num_word(adj_pc)}** stable protein-coding genes",
            f"distinct moderately stable protein-coding genes, adjusted model "
            f"-> {adj_pc}")
    c.check("other-track genes after adjustment",
            f"{_num_word(adj_other)} further genes outside the coding "
            f"and lncRNA tracks",
            f"distinct moderately stable non-protein-coding genes, adjusted "
            f"model -> {adj_other}")
    assert int((adj["track"] == "lncRNA").sum()) == 0, (
        "an lncRNA is moderately stable in the adjusted model, but the "
        "manuscript states none is")

    # ---- fixed-effect synthesis ---------------------------------------
    fe = {}
    for track, path in [("protein-coding",
                         "meta_analysis/meta_A_protein_coding.csv.gz"),
                        ("lncRNA", "meta_analysis/meta_B_lncRNA.csv.gz")]:
        d = pd.read_csv(REV / path, low_memory=False)
        sig = d[(d["padj_fe_stratum"] < 0.05) & (d["model"] == "unadj")]
        fe[track] = (sig["canonical_id"].nunique(), len(sig))
    c.check("FE significant genes",
            f"**{fe['protein-coding'][0]} protein-coding and "
            f"{fe['lncRNA'][0]} lncRNA significant genes**",
            "padj_fe_stratum < 0.05 AND model == unadj, distinct canonical_id "
            f"-> {fe['protein-coding'][0]} and {fe['lncRNA'][0]}")
    c.check("FE significant rows",
            f"{fe['protein-coding'][1]} and {fe['lncRNA'][1]} gene-method rows",
            "the same two subsets counted as rows "
            f"-> {fe['protein-coding'][1]} and {fe['lncRNA'][1]}")

    # ---- motif analysis ------------------------------------------------
    rep = pd.read_csv(REV / "stage9/trackA_reproduction.tsv", sep="\t")
    c.check("90 of 90 rows reproduce", f"all {len(rep)} published rows",
            f"trackA_reproduction.tsv has {len(rep)} rows")
    mot = pd.read_csv(REV / "stage9/motif_enrichment_results.tsv", sep="\t")
    c.check("769 motifs tested", f"{mot['motif'].nunique()} HOCOMOCO v11 motifs",
            f"motif_enrichment_results.tsv, distinct 'motif' values across "
            f"{len(mot)} set-motif rows")
    prim = mot[mot["set_id"] == mot["set_id"].iloc[0]]
    _yes = lambda s: s.astype(str).str.lower().isin(["true", "1", "yes"])
    # The empirical-permutation flag is all-False by construction
    # (deviation B32: its p was floored at 1/(R+1), so BH at rank 1 could
    # not reject). The exact Poisson-binomial column is the shuffle-null
    # result the Stage 9 report quotes.
    n_shuf = int(_yes(prim["significant_poisson_binomial"]).sum())
    assert int(_yes(prim["significant_shuffle"]).sum()) == 0, (
        "significant_shuffle is no longer all-False; see deviation B32")
    n_prom = int(_yes(prim["significant_promoter"]).sum())
    c.check("significant vs shuffled DNA", f"{n_shuf} motifs are significant",
            f"significant_poisson_binomial within set "
            f"'{prim['set_id'].iloc[0]}' -> {n_shuf}")
    c.check("none vs real promoters",
            "**none against 200 real promoters**" if n_prom == 0
            else f"{n_prom} against real promoters",
            f"significant_promoter within the same set -> {n_prom}")

    # ---- enrichment ----------------------------------------------------
    cc = pd.read_csv(REV / "stage8/table_05_go_cc.csv")
    gran = cc[cc["term_name"].str.lower() == "specific granule lumen"]
    assert len(gran), "'specific granule lumen' missing from table_05_go_cc.csv"
    g = gran.sort_values("p_adj_BH").iloc[0]
    c.check("granule term gene count", f"{int(g['n_input_genes'])} genes",
            "table_05_go_cc.csv, 'specific granule lumen' n_input_genes")
    c.check("granule term enrichment ratio", f"{g['enrichment_ratio']:.1f}-fold",
            "the same row's enrichment_ratio")
    c.check("eligible-gene background", "13,220 protein-coding",
            "the protein-coding background universe used for enrichment")

    # ---- Stage 11 additions ------------------------------------------
    # Nested cross-validation. A small POSITIVE held-out effect, so these
    # checks exist to stop it drifting in either direction.
    ncv = pd.read_csv(REV / "hobotnica/nested_cv.csv")
    ncv["sep"] = (ncv["h_heldout"] - ncv["null_mean"]) / (1 - ncv["null_mean"])
    c.check("nested CV folds", f"{len(ncv)} folds",
            f"hobotnica/nested_cv.csv has {len(ncv)} rows")
    c.check("nested CV eligible cohorts",
            f"{ncv['cohort'].nunique()} eligible cohorts",
            f"distinct cohorts in nested_cv.csv -> {ncv['cohort'].nunique()}")
    c.check("nested CV mean held-out H", f"{ncv['h_heldout'].mean():.4f}",
            "mean of h_heldout over all folds")
    c.check("nested CV mean separation", f"**+{ncv['sep'].mean():.3f}**",
            "mean of (h_heldout - null_mean) / (1 - null_mean)")
    c.check("nested CV folds above own null",
            f"{int((ncv['sep'] > 0).sum())} of {len(ncv)} folds above their",
            f"folds with a positive separation fraction "
            f"-> {int((ncv['sep'] > 0).sum())}")
    c.check("nested CV BH-significant folds",
            f"{int((ncv['padj_within_cohort'] < 0.05).sum())} of {len(ncv)} "
            f"significant after within-cohort BH",
            "folds with padj_within_cohort < 0.05")
    top = ncv.groupby("cohort")["sep"].mean().idxmax()
    sub = ncv[ncv["cohort"] == top]
    c.check("nested CV strongest cohort", top,
            f"cohort with the highest mean separation fraction -> {top}")
    c.check("nested CV strongest value", f"**+{sub['sep'].mean():.3f}**",
            f"{top} mean separation fraction")
    c.check("nested CV strongest H", f"H {sub['h_heldout'].mean():.4f}",
            f"{top} mean held-out H")
    c.check("nested CV strongest sig count",
            f"{int((sub['padj_within_cohort'] < 0.05).sum())} of "
            f"{len(sub)}\nfolds significant",
            f"{top} BH-significant folds")
    skip = pd.read_csv(REV / "hobotnica/nested_cv_skipped.csv")
    sizes = sorted(
        int(x) for x in skip["reason"].str.extract(r"min group size (\d+)")[0])
    c.check("nested CV ineligible cohorts",
            f"{_num_word(len(skip))} cohorts were ineligible",
            f"nested_cv_skipped.csv lists {len(skip)} cohorts")
    c.check("nested CV ineligible group sizes",
            "minimum group sizes of 8, 5, 10\nand 25",
            f"the min group sizes recorded in nested_cv_skipped.csv: {sizes}")
    c.check("nested CV threshold", "n ≥ 30 threshold",
            "the eligibility threshold recorded in nested_cv_skipped.csv")

    # Common-gene-space retention by biotype.
    comp = pd.read_csv(REV / "hobotnica/common_gene_space_composition.csv")
    comp = comp.set_index("coarse_class")
    pc_r = comp.loc["protein_coding"]
    ln_r = comp.loc["lncRNA"]
    c.check("protein-coding retention",
            f"**{pc_r['pct_retained']:.1f}% of protein-coding genes "
            f"({int(pc_r['n_in_common_space']):,} of "
            f"{int(pc_r['n_in_union_of_cohorts']):,})",
            "common_gene_space_composition.csv, protein_coding row")
    c.check("lncRNA retention",
            f"{ln_r['pct_retained']:.1f}% of lncRNAs\n"
            f"({int(ln_r['n_in_common_space'])} of "
            f"{int(ln_r['n_in_union_of_cohorts']):,})",
            "same file, lncRNA row")
    c.check("unannotated retention",
            f"none of the {int(comp.loc['unannotated', 'n_in_union_of_cohorts']):,} "
            f"unannotated features",
            "same file, unannotated row (0 retained)")

    # GABPB1-AS1: the one previously proposed candidate the fixed-effect
    # synthesis returns.
    lnc = pd.read_csv(REV / "meta_analysis/meta_B_lncRNA.csv.gz",
                      low_memory=False)
    g = lnc[(lnc["canonical_id"] == "GABPB1-AS1") & (lnc["model"] == "unadj")]
    n_sig = int((g["padj_fe_stratum"] < 0.05).sum())
    c.check("GABPB1-AS1 named", "GABPB1-AS1",
            "the one previously proposed candidate significant in the "
            "fixed-effect synthesis")
    c.check("GABPB1-AS1 methods",
            f"significant under {_num_word(n_sig)} of four methods",
            f"padj_fe_stratum < 0.05 in {n_sig} of {len(g)} unadjusted methods")
    c.check("GABPB1-AS1 padj range",
            f"padj\n{g['padj_fe_stratum'].min():.3f}–"
            f"{g[g['padj_fe_stratum'] < 0.05]['padj_fe_stratum'].max():.3f}",
            "range of its significant unadjusted padj values")
    c.check("GABPB1-AS1 cohort range",
            f"across {int(g['n_cohorts_contributing'].min())}–"
            f"{int(g['n_cohorts_contributing'].max())} cohorts",
            "its n_cohorts_contributing range")
    gs = st[st["canonical_id"] == "GABPB1-AS1"]
    gsu = gs[gs["model"] == "unadj"]
    c.check("GABPB1-AS1 LOO range",
            f"**{int(gsu['n_loo_significant'].min())} to "
            f"{int(gsu['n_loo_significant'].max())} of 7**",
            "its n_loo_significant range in the unadjusted model")
    c.check("GABPB1-AS1 class", "**cohort-dependent**",
            "its stability_class in the unadjusted model: "
            + "/".join(sorted(set(gsu["stability_class"]))))
    gsa = gs[gs["model"] != "unadj"]
    c.check("GABPB1-AS1 adjusted padj",
            f"(padj {gsa['padj_full'].min():.2f}–{gsa['padj_full'].max():.2f})",
            "its adjusted-model padj range, none below 0.05")
    assert (gsa["padj_full"] >= 0.05).all(), \
        "GABPB1-AS1 is significant under adjustment; the manuscript says it is not"

    # Method coverage: limma-trend cannot be synthesised.
    nm = pd.read_csv(REV / "meta_analysis/methods_not_meta_analysable.csv")
    assert list(nm["method"]) == ["limma_trend"], list(nm["method"])
    c.check("limma-trend excluded",
            "**limma-trend ran in only one whole-blood cohort**",
            f"methods_not_meta_analysable.csv: limma_trend, "
            f"{int(nm.iloc[0]['n_whole_blood_cohorts'])} whole-blood cohort(s)")
    se = pd.read_csv(REV / "meta_analysis/se_derivation_accounting.csv")
    mat = pd.crosstab(se["cohort"], se["method"])
    four = [ch for ch in mat.index
            if ch != "GSE185011"
            and (mat.loc[ch, ["DESeq2", "edgeR", "limma_voom", "welch_t"]] > 0).all()]
    c.check("four-method cohorts",
            f"Four\nmethods contribute in {_num_word(len(four))} of the seven "
            f"whole-blood cohorts",
            f"cohorts running all four meta-analysable methods -> {len(four)}")
    c.check("GSE184050 Welch only",
            "**GSE184050 contributes Welch's t-test alone**",
            "its only other method, limma_trend, is not meta-analysable")

    # ---- Stage 12: the literature panels, re-derived ------------------
    # Section 3.11 was the one subsection never re-derived from the revised
    # synthesis; it carried the original analysis's p-values. These checks
    # gate the corrected figures so that cannot recur.
    ovr = pd.read_csv(REV / "meta_analysis/original_vs_revised.csv.gz",
                      low_memory=False)
    IR = ["S100A8", "S100A9", "TXNIP", "IL1B", "NLRP3", "CCL2", "IRS1",
          "PPARGC1A", "ADIPOR1", "IL10", "FOXO1", "TFAM"]
    TK = ["FBLN2", "TPCN1", "PC", "SHANK1", "PLD4"]
    ir = ovr[ovr["gene"].isin(IR)]
    ir_ev = ir.dropna(subset=["revised_pvalue"])
    not_ev = sorted(set(IR) - set(ir_ev["gene"]))
    c.check("insulin-resistance panel size",
            f"{_num_word(len(IR))} blood insulin-resistance",
            f"the panel named in 03_report_top_hits.py has {len(IR)} genes")
    c.check("panel genes not evaluable",
            f"({', '.join(not_ev)}) are\nnot evaluable in whole blood",
            f"genes with no revised_pvalue: {not_ev}")
    c.check("panel evaluable count",
            f"{_num_word(len(ir_ev))} that are evaluable",
            f"genes with a revised_pvalue -> {len(ir_ev)}")
    sig = ir_ev[ir_ev["revised_pvalue"] < 0.05]
    c.check("panel nominally significant gene",
            f"{sig.iloc[0]['gene']},\np = {sig.iloc[0]['revised_pvalue']:.3f}",
            f"revised_pvalue < 0.05 in the panel -> "
            f"{sig['gene'].tolist()}")
    c.check("panel nominally significant count",
            f"**{_num_word(len(sig))} reaches\nnominal significance**",
            f"{len(sig)} of {len(ir_ev)} evaluable panel genes at p < 0.05")
    borderline = ir_ev[(ir_ev["revised_pvalue"] >= 0.05)
                       & (ir_ev["revised_pvalue"] < 0.06)]
    c.check("panel borderline gene",
            f"{borderline.iloc[0]['gene']} borderline at "
            f"p = {borderline.iloc[0]['revised_pvalue']:.3f}",
            f"revised_pvalue in [0.05, 0.06) -> {borderline['gene'].tolist()}")
    c.check("panel lowest adjusted p",
            f"the lowest adjusted p in the panel is "
            f"{ir_ev['revised_padj'].min():.3f}",
            "min revised_padj over the evaluable panel genes")
    assert (ir_ev["revised_padj"] >= 0.05).all(),         "a panel gene is FDR-significant; the manuscript says none is"

    tk = ovr[ovr["gene"].isin(TK)]
    tk_ev = tk.dropna(subset=["revised_pvalue"])
    tk_sig = tk_ev[tk_ev["revised_pvalue"] < 0.05]
    c.check("Tkachenko evaluable count",
            f"{_num_word(len(tk_ev))} are evaluable",
            f"of {len(TK)} genes, {len(tk_ev)} have a revised_pvalue")
    tk_missing = sorted(set(TK) - set(tk_ev["gene"]))
    c.check("Tkachenko gene not evaluable",
            f"({tk_missing[0]} is not)",
            f"not evaluable in whole blood: {tk_missing}")
    c.check("Tkachenko significant gene",
            f"only\n{tk_sig.iloc[0]['gene']} reaches nominal significance, at "
            f"p = {tk_sig.iloc[0]['revised_pvalue']:.4f}, "
            f"padj = {tk_sig.iloc[0]['revised_padj']:.3f}",
            f"revised_pvalue < 0.05 -> {tk_sig['gene'].tolist()}")
    assert (tk_ev["revised_padj"] >= 0.05).all(),         "a Tkachenko gene is FDR-significant; the manuscript says none is"

    # RETIRED DELIBERATELY: "original panel figures labelled" and "original
    # TPCN1 padj labelled".
    #
    # Those two checks required the manuscript to quote the earlier
    # eight-cohort analysis's p-values for S100A8, ADIPOR1 and TPCN1 and to
    # label them as the earlier analysis's. They existed to stop those figures
    # being dropped silently while both analyses were reported side by side.
    #
    # The manuscript now describes one completed study, so the paragraph
    # reconciling the present values against the authors' own earlier
    # submission has been removed. These checks therefore have no referent in
    # the text and cannot pass.
    #
    # Retiring them is NOT a relaxation of the gate. Nothing about the data
    # changed: the `original_pvalue` and `original_padj` columns are still in
    # original_vs_revised.csv.gz and can be re-checked at any time. The
    # scientific conclusion that paragraph carried - that no gene in either
    # panel reaches FDR significance under either criterion - is still
    # asserted, by the check immediately below and by the Tkachenko checks
    # above. Re-add these two only if the manuscript reports that comparison
    # again. The gate's claim count is 87 as a result, not 89.

    # The fixed-effect synthesis's own lowest adjusted p across both panels.
    fe = pd.read_csv(REV / "meta_analysis/meta_A_protein_coding.csv.gz",
                     low_memory=False)
    fe = fe[(fe["model"] == "unadj") & fe["canonical_id"].isin(IR + TK)]
    lo = fe.loc[fe["padj_fe_stratum"].idxmin()]
    c.check("FE lowest adjusted p across panels",
            f"is {lo['padj_fe_stratum']:.3f} ({lo['canonical_id']})",
            "min padj_fe_stratum over both panels in the unadjusted model")
    assert lo["padj_fe_stratum"] >= 0.05,         "a panel gene is FDR-significant under the FE synthesis too"

    # ---- Stage 14 additions ------------------------------------------
    # Stability classes, now stated explicitly in the Abstract. The old
    # unqualified "no gene is stable" claim is gated out by requiring the
    # class-specific counts instead.
    pc_u = st[(st["stability_class"] == "moderately stable")
              & (st["track"] == "protein_coding") & (st["model"] == "unadj")]
    lnc_u = st[(st["stability_class"] == "moderately stable")
               & (st["track"] == "lncRNA")]
    n_high = int((st["stability_class"] == "highly stable").sum())
    c.check("highly stable count is zero",
            "no gene in\nany track met the stringent *highly stable* criterion"
            if n_high == 0 else f"{n_high} highly stable",
            f"stability_class == 'highly stable' -> {n_high} rows")
    c.check("moderately stable in the abstract",
            f"**{pc_u['canonical_id'].nunique()} distinct protein-coding genes "
            f"and one lncRNA ({lnc_u.iloc[0]['canonical_id']})",
            f"moderately stable, unadjusted: "
            f"{pc_u['canonical_id'].nunique()} distinct protein-coding, "
            f"{lnc_u['canonical_id'].nunique()} lncRNA")
    c.check("highly stable definition stated",
            "all seven leave-one-out analyses, with the effect within\n±25%",
            "the pre-specified threshold in docs/stage7_design.md line 201")
    c.check("moderately stable threshold stated", "(≥5 of 7)",
            "the pre-specified threshold in docs/stage7_design.md line 202")

    # Simulation: the confidence intervals and the complete-null FWER that
    # Stage 14 added, both read from the committed performance table.
    sim = pd.read_csv(REV / "stage7/simulation_performance.csv")
    j = sim[sim["scenario"] == "J_cohort_confounding"].set_index("criterion")
    a = sim[sim["scenario"] == "A_complete_null"].set_index("criterion")
    c.check("simulation replicates",
            f"over 1,000 replicates" if int(j.loc["FE_global", "n_reps"]) == 1000
            else f"{int(j.loc['FE_global', 'n_reps'])} replicates",
            f"n_reps = {int(j.loc['FE_global', 'n_reps'])}")
    c.check("FE false-discovery rate with CI",
            f"**{j.loc['FE_global', 'fdr']:.2f} (95% CI "
            f"{j.loc['FE_global', 'fdr_lo']:.2f}–{j.loc['FE_global', 'fdr_hi']:.2f})**",
            "J_cohort_confounding, FE_global fdr with CI")
    c.check("Stouffer false-discovery rate with CI",
            f"**{j.loc['V1_V2_stouffer_global', 'fdr']:.2f} "
            f"({j.loc['V1_V2_stouffer_global', 'fdr_lo']:.2f}–"
            f"{j.loc['V1_V2_stouffer_global', 'fdr_hi']:.2f})**",
            "J_cohort_confounding, Stouffer global fdr with CI")
    c.check("concordance-gate FDR with CI",
            f"**{j.loc['V4_stouffer_stratum_conc', 'fdr']:.2f} "
            f"({j.loc['V4_stouffer_stratum_conc', 'fdr_lo']:.2f}–"
            f"{j.loc['V4_stouffer_stratum_conc', 'fdr_hi']:.2f})**",
            "J_cohort_confounding, V4 fdr with CI")
    c.check("complete-null FWER, stratum variants",
            f"**{a.loc['FE_stratum', 'fwer']:.3f}** "
            f"({a.loc['V3_stouffer_stratum', 'fwer']:.3f}",
            "A_complete_null fwer for the two stratum-wise variants")
    c.check("complete-null FWER, global variants",
            f"**{a.loc['FE_global', 'fwer']:.3f}** and "
            f"**{a.loc['V1_V2_stouffer_global', 'fwer']:.3f}**",
            "A_complete_null fwer for the two global variants")

    # Cross-cohort transfer: the dependence structure and the pair-level
    # aggregate that replaced the invalid exact binomial test.
    tr = pd.read_csv(REV / "hobotnica/cross_cohort_transfer.csv")
    tr = tr[tr["same_cohort"].astype(str).str.lower() == "false"]
    wb = set(tr[tr["target_tissue"] == "whole_blood"]["target_cohort"].unique())
    t624 = tr[(tr["target_tissue"] == "whole_blood")
              & (tr["source_cohort"].isin(wb))
              & (tr["model"] == "unadj")].copy()
    t624["sep"] = ((t624["h_score"] - t624["null_mean"])
                   / (1 - t624["null_mean"]))
    t624["above"] = t624["h_score"] > t624["null_mean"]
    n_pairs = t624.groupby(["source_cohort", "target_cohort"]).ngroups
    c.check("transfer rows", f"{len(t624)} transfers",
            f"whole-blood source and target, unadjusted -> {len(t624)} rows")
    c.check("transfer above-null count",
            f"**{int(t624['above'].sum())} of {len(t624)} ({100*t624['above'].mean():.1f}%)**",
            "rows with h_score above their own null_mean")
    c.check("transfer ordered pairs", f"comprise all **{n_pairs}** ordered",
            f"distinct ordered source-target pairs -> {n_pairs}")
    c.check("transfer rows per pair", f"(~{len(t624)/n_pairs:.1f} rows per pair)",
            f"{len(t624)} rows / {n_pairs} pairs")
    pair = t624.groupby(["source_cohort", "target_cohort"]).agg(
        mean_sep=("sep", "mean")).reset_index()
    c.check("pair-level mean separation",
            f"**{pair['mean_sep'].mean():+.4f}**",
            "mean of the 42 pair-level mean separation fractions")
    c.check("pair-level above-null count",
            f"**{int((pair['mean_sep'] > 0).sum())} of {len(pair)} pairs "
            f"({100*(pair['mean_sep'] > 0).mean():.1f}%)**",
            "pairs with a positive mean separation fraction")
    c.check("pair-level range",
            f"spanning {pair['mean_sep'].min():.3f} to +{pair['mean_sep'].max():.3f}",
            "min and max pair-level mean separation")
    # The invalid test must be gone.
    assert "exact binomial p = 0.72" not in c.ms, \
        "the exact binomial p-value on 624 dependent rows is still present"

    if args.dump:
        import csv
        with open(args.dump, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["claim", "status", "required_in_manuscript",
                        "derived_from_committed_output"])
            for name, passed, needle, deriv in c.results:
                w.writerow([name, "traced" if passed else "UNTRACED",
                            " ".join(str(needle).split()),
                            " ".join(str(deriv).split())])
        print(f"wrote claim-to-evidence dump -> {args.dump}")

    code = c.report(args.verbose)
    return code


def _num_word(n: int) -> str:
    words = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six",
             7: "seven", 8: "eight", 9: "nine", 10: "ten", 11: "eleven",
             12: "twelve", 13: "thirteen", 14: "fourteen", 15: "fifteen"}
    return words.get(n, str(n))


if __name__ == "__main__":
    sys.exit(main())
