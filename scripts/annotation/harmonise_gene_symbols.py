#!/usr/bin/env python3
"""
harmonise_gene_symbols.py
=========================
Resolves deprecated gene symbols to their current HGNC-approved symbols, and
quantifies how many loci the original analysis split across two symbol vintages.

Context (see docs/stage3_annotation_report.md Part B). The eight cohorts do not
share a gene-identifier namespace. Five cohorts use older HGNC symbol vintages, so
1,374 analysed symbols have no GENCODE v44 record; where the modern counterpart is
ALSO present in the analysed set, the same locus is represented twice with
disjoint cohort coverage, and the meta-analysis treats the two halves as unrelated
genes. The clearest case is H2AFY (3 cohorts, meta padj 0.126, reported as a
100%-concordant candidate) and MACROH2A1 (the other 5 cohorts, padj 0.908).

Authority: HGNC's own complete set (data/reference/hgnc_complete_set.txt), using
`prev_symbol` (formally superseded symbols) in preference to `alias_symbol`
(informal synonyms), because only the former asserts "this symbol WAS this gene".
Where a deprecated symbol maps to more than one current symbol, nothing is
guessed: the case is flagged as ambiguous and left unresolved.

Inputs : data/reference/hgnc_complete_set.txt
         results/revised/annotation/symbol_annotation_v44.csv.gz
         data/tables/meta_analysis_deg_all_genes.csv   (the analysed gene set)
         data/tables/per_cohort_deg_all.csv            (per-cohort coverage)
Outputs: results/revised/annotation/symbol_harmonisation_map.csv
         results/revised/annotation/split_loci.csv
         results/revised/annotation/harmonisation_summary.txt
"""
from __future__ import annotations

from collections import defaultdict
from pathlib import Path

import pandas as pd

HGNC = Path("data/reference/hgnc_complete_set.txt")
ANN = Path("results/revised/annotation/symbol_annotation_v44.csv.gz")
META = Path("data/tables/meta_analysis_deg_all_genes.csv")
PERCOHORT = Path("data/tables/per_cohort_deg_all.csv")
OUT = Path("results/revised/annotation")


def split_field(v) -> list[str]:
    if not isinstance(v, str) or not v.strip():
        return []
    return [x.strip() for x in v.split("|") if x.strip()]


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    lines: list[str] = []

    def emit(s=""):
        print(s)
        lines.append(s)

    hgnc = pd.read_csv(HGNC, sep="\t", dtype=str, low_memory=False)
    hgnc = hgnc[hgnc["status"] == "Approved"]
    emit(f"HGNC approved records: {len(hgnc):,}")

    # deprecated/alias symbol -> set of current approved symbols
    prev_map: dict[str, set[str]] = defaultdict(set)
    alias_map: dict[str, set[str]] = defaultdict(set)
    ens_of: dict[str, str] = {}
    for r in hgnc.itertuples(index=False):
        cur = r.symbol
        ens_of[cur] = getattr(r, "ensembl_gene_id") or ""
        for p in split_field(getattr(r, "prev_symbol")):
            prev_map[p].add(cur)
        for a in split_field(getattr(r, "alias_symbol")):
            alias_map[a].add(cur)

    approved = set(hgnc["symbol"])
    emit(f"distinct previous symbols : {len(prev_map):,}")
    emit(f"distinct alias symbols    : {len(alias_map):,}")

    ann = pd.read_csv(ANN)
    gencode_symbols = set(ann["gene_symbol"])
    meta = pd.read_csv(META, index_col=0)
    analysed = list(meta.index.astype(str))
    unannotated = [g for g in analysed if g not in gencode_symbols]
    emit("")
    emit(f"analysed genes                       : {len(analysed):,}")
    emit(f"  with no GENCODE v44 symbol record  : {len(unannotated):,}")

    # --- resolve ------------------------------------------------------------
    rows = []
    for g in unannotated:
        via, targets = "", set()
        if g in prev_map:
            via, targets = "prev_symbol", prev_map[g]
        elif g in alias_map:
            via, targets = "alias_symbol", alias_map[g]
        resolved = ""
        status = "unresolved"
        if len(targets) == 1:
            resolved = next(iter(targets))
            status = "resolved"
        elif len(targets) > 1:
            status = "ambiguous"
        rows.append({
            "analysed_symbol": g,
            "resolution_status": status,
            "resolved_via": via,
            "current_symbol": resolved,
            "candidate_targets": ";".join(sorted(targets)),
            "current_symbol_in_gencode_v44": resolved in gencode_symbols if resolved else False,
            "current_symbol_also_analysed": resolved in set(analysed) if resolved else False,
            "ensembl_gene_id": ens_of.get(resolved, "") if resolved else "",
        })
    hmap = pd.DataFrame(rows)

    n_res = int((hmap.resolution_status == "resolved").sum())
    n_amb = int((hmap.resolution_status == "ambiguous").sum())
    n_un = int((hmap.resolution_status == "unresolved").sum())
    emit(f"    resolved to a single current symbol : {n_res:,} ({100*n_res/len(hmap):.1f}%)")
    emit(f"    ambiguous (>1 candidate, left alone): {n_amb:,}")
    emit(f"    unresolved (not in HGNC at all)     : {n_un:,}")
    emit(f"    via prev_symbol  : {int((hmap.resolved_via=='prev_symbol').sum()):,}")
    emit(f"    via alias_symbol : {int((hmap.resolved_via=='alias_symbol').sum()):,}")

    # --- split loci ---------------------------------------------------------
    split = hmap[(hmap.resolution_status == "resolved") & hmap.current_symbol_also_analysed].copy()
    emit("")
    emit("=" * 92)
    emit("SPLIT LOCI: the same gene analysed twice, under two symbol vintages")
    emit("=" * 92)
    emit(f"count: {len(split):,}")

    per = pd.read_csv(PERCOHORT)
    cohorts_of = per.groupby("gene")["cohort"].apply(lambda s: frozenset(s)).to_dict()
    m = meta
    recs = []
    for r in split.itertuples(index=False):
        old, new = r.analysed_symbol, r.current_symbol
        c_old = cohorts_of.get(old, frozenset())
        c_new = cohorts_of.get(new, frozenset())
        recs.append({
            "deprecated_symbol": old,
            "current_symbol": new,
            "resolved_via": r.resolved_via,
            "n_cohorts_old": len(c_old),
            "n_cohorts_new": len(c_new),
            "cohorts_disjoint": len(c_old & c_new) == 0,
            "n_cohorts_combined": len(c_old | c_new),
            "padj_old": float(m.loc[old, "padj_meta"]) if old in m.index else None,
            "padj_new": float(m.loc[new, "padj_meta"]) if new in m.index else None,
            "p_old": float(m.loc[old, "pvalue_meta"]) if old in m.index else None,
            "p_new": float(m.loc[new, "pvalue_meta"]) if new in m.index else None,
            "conc_old": float(m.loc[old, "concordant_frac"]) if old in m.index else None,
            "conc_new": float(m.loc[new, "concordant_frac"]) if new in m.index else None,
            "cohorts_old": ",".join(sorted(c_old)),
            "cohorts_new": ",".join(sorted(c_new)),
        })
    sp = pd.DataFrame(recs)
    if len(sp):
        sp = sp.sort_values("p_old")
        n_disj = int(sp.cohorts_disjoint.sum())
        emit(f"  with PERFECTLY DISJOINT cohort sets : {n_disj:,} ({100*n_disj/len(sp):.1f}%)")
        emit(f"  (disjointness is the signature of a vintage split: no cohort can")
        emit(f"   report a gene under two symbols at once)")
        emit("")
        emit("the 15 split loci whose deprecated half ranked best in the published analysis:")
        cols = ["deprecated_symbol", "current_symbol", "n_cohorts_old", "n_cohorts_new",
                "cohorts_disjoint", "p_old", "padj_old", "conc_old", "p_new", "padj_new"]
        emit(sp[cols].head(15).to_string(index=False))

        # How many split loci had the deprecated half ranked in the top 100?
        top100 = set(m.sort_values("pvalue_meta").head(100).index)
        in_top = sp[sp.deprecated_symbol.isin(top100)]
        emit("")
        emit(f"split loci whose DEPRECATED half is in the published top 100: {len(in_top)}")
        if len(in_top):
            emit(in_top[["deprecated_symbol", "current_symbol", "p_old", "padj_old",
                         "p_new", "padj_new"]].to_string(index=False))

    # --- verify the H2AFY case from authoritative data ----------------------
    emit("")
    emit("=" * 92)
    emit("VERIFICATION of the H2AFY case against HGNC (not from recollection)")
    emit("=" * 92)
    for s in ["H2AFY", "H2AFY2", "SARS", "ATP5A1"]:
        tgt = prev_map.get(s, set()) or alias_map.get(s, set())
        route = "prev_symbol" if s in prev_map else ("alias_symbol" if s in alias_map else "none")
        emit(f"  {s:<10} -> {sorted(tgt) if tgt else 'NOT FOUND'}   (via {route})")
    row = hgnc[hgnc.symbol == "MACROH2A1"]
    if len(row):
        r = row.iloc[0]
        emit(f"  HGNC record for MACROH2A1: hgnc_id={r['hgnc_id']}, "
             f"name={r['name']!r}, prev_symbol={r['prev_symbol']!r}, "
             f"location={r['location']}, ensembl={r['ensembl_gene_id']}")

    hmap.to_csv(OUT / "symbol_harmonisation_map.csv", index=False)
    if len(sp):
        sp.to_csv(OUT / "split_loci.csv", index=False)
    (OUT / "harmonisation_summary.txt").write_text("\n".join(lines), encoding="utf-8")
    print(f"\nwrote {OUT/'symbol_harmonisation_map.csv'}")
    if len(sp):
        print(f"wrote {OUT/'split_loci.csv'}")
    print(f"wrote {OUT/'harmonisation_summary.txt'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
