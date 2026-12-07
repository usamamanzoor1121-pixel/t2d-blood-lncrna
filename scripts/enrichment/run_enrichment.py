#!/usr/bin/env python3
"""
run_enrichment.py — Stage 8 functional enrichment.

Runs the pre-specified grid from docs/stage8_design.md: four gene-set inputs
(S1 primary, S2-S4 sensitivity) x five databases (GO BP/MF/CC, KEGG, Reactome)
x the pre-specified backgrounds (B1 primary; B2/B3/B4 as sensitivity), plus an
IEA-excluded GO run and a rank-based complement that does not depend on the
significance cut which defined S1 and S2.

Every combination writes its full result, significant or not. If nothing
survives Benjamini-Hochberg, the tables say so and the interpretation follows
the statistics - no threshold is relaxed and no background is widened to produce
a finding.

Usage (from the repository root, inside the venv):
    python3 scripts/enrichment/run_enrichment.py
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import annotation_sources as A  # noqa: E402
import diagnostics  # noqa: E402
import gene_sets as G  # noqa: E402
import ora  # noqa: E402

OUT = Path("results/revised/stage8")
REFERENCE = Path("data/reference")

#: Resource files whose provenance is recorded alongside the results.
RESOURCE_FILES = [
    "go-basic.obo", "goa_human.gaf.gz", "NCBI2Reactome_All_Levels.txt",
    "ReactomePathways.txt", "ReactomePathwaysRelation.txt",
    "kegg_pathway_hsa_list.tsv", "kegg_pathway_hsa_link.tsv",
    "kegg_info.txt", "kegg_info_pathway.txt", "reactome_version.txt",
    "hgnc_complete_set.txt",
]
RESOURCE_URLS = {
    "go-basic.obo": "https://current.geneontology.org/ontology/go-basic.obo",
    "goa_human.gaf.gz": "https://current.geneontology.org/annotations/goa_human.gaf.gz",
    "NCBI2Reactome_All_Levels.txt":
        "https://reactome.org/download/current/NCBI2Reactome_All_Levels.txt",
    "ReactomePathways.txt": "https://reactome.org/download/current/ReactomePathways.txt",
    "ReactomePathwaysRelation.txt":
        "https://reactome.org/download/current/ReactomePathwaysRelation.txt",
    "kegg_pathway_hsa_list.tsv": "https://rest.kegg.jp/list/pathway/hsa",
    "kegg_pathway_hsa_link.tsv": "https://rest.kegg.jp/link/pathway/hsa",
    "kegg_info.txt": "https://rest.kegg.jp/info/kegg",
    "kegg_info_pathway.txt": "https://rest.kegg.jp/info/pathway",
    "reactome_version.txt": "https://reactome.org/ContentService/data/database/version",
    "hgnc_complete_set.txt":
        "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
}
ACCESS_DATE = "2026-11-13"

#: The two genes S1 shares with the Stage 7 PC-B neutrophil-granule positive
#: control. Used to test whether S1's granule signal is independent of that
#: overlap rather than carried by it.
PC_B_OVERLAP = {"CAMP", "MMP8"}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_resource_provenance(versions: dict[str, str]) -> None:
    rows = []
    for name in RESOURCE_FILES:
        p = REFERENCE / name
        if not p.exists():
            rows.append({"file": name, "present": False, "url": RESOURCE_URLS.get(name, ""),
                         "access_date": ACCESS_DATE, "version": versions.get(name, ""),
                         "bytes": 0, "sha256": ""})
            continue
        rows.append({"file": name, "present": True, "url": RESOURCE_URLS.get(name, ""),
                     "access_date": ACCESS_DATE, "version": versions.get(name, ""),
                     "bytes": p.stat().st_size, "sha256": sha256(p)})
    pd.DataFrame(rows).to_csv(OUT / "annotation_resource_provenance.csv", index=False)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    t_start = time.time()

    # ---------------------------------------------------------------- inputs --
    print("loading annotation resources ...", flush=True)
    bridge = A.load_hgnc_bridge()
    ontology = A.load_go_ontology()
    gaf, gaf_date = A.load_goa_human()
    go_all, go_meta, go_stats = A.build_go_term_genes(gaf, ontology, bridge,
                                                      exclude_iea=False)
    go_noiea, _, go_noiea_stats = A.build_go_term_genes(gaf, ontology, bridge,
                                                        exclude_iea=True)
    kegg, kegg_meta, kegg_stats = A.load_kegg(bridge)
    reactome, reactome_meta, reactome_stats = A.load_reactome(bridge)
    kegg_release = (REFERENCE / "kegg_info_pathway.txt").read_text(
        encoding="utf-8", errors="replace").strip().splitlines()
    kegg_release = next((l.strip() for l in kegg_release if "Last update" in l), "unknown")
    reactome_version = (REFERENCE / "reactome_version.txt").read_text().strip()

    versions = {
        "go-basic.obo": ontology.version,
        "goa_human.gaf.gz": f"GAF 2.2, generated {gaf_date}",
        "kegg_pathway_hsa_list.tsv": kegg_release,
        "kegg_pathway_hsa_link.tsv": kegg_release,
        "NCBI2Reactome_All_Levels.txt": f"Reactome v{reactome_version}",
        "ReactomePathways.txt": f"Reactome v{reactome_version}",
        "ReactomePathwaysRelation.txt": f"Reactome v{reactome_version}",
        "hgnc_complete_set.txt": "HGNC complete set, fetched in Stage 3",
    }
    write_resource_provenance(versions)

    databases = {
        "GO:BP": (go_all["BP"], go_meta[go_meta.database.eq("GO:BP")]),
        "GO:MF": (go_all["MF"], go_meta[go_meta.database.eq("GO:MF")]),
        "GO:CC": (go_all["CC"], go_meta[go_meta.database.eq("GO:CC")]),
        "KEGG": (kegg, kegg_meta),
        "Reactome": (reactome, reactome_meta),
    }
    databases_noiea = {
        "GO:BP": (go_noiea["BP"], go_meta[go_meta.database.eq("GO:BP")]),
        "GO:MF": (go_noiea["MF"], go_meta[go_meta.database.eq("GO:MF")]),
        "GO:CC": (go_noiea["CC"], go_meta[go_meta.database.eq("GO:CC")]),
    }
    for name, (tg, _m) in databases.items():
        print(f"  {name:<10} terms={len(tg)}", flush=True)

    # ------------------------------------------------------------- gene sets --
    cls = G.load_stability_classification()
    meta_a = G.load_meta_a()
    s1 = G.build_s1_stability_filtered(cls)
    s2 = G.build_s2_stage6_significant(meta_a)
    s3 = G.build_s3_original_candidates()
    s4 = G.build_s4_positive_controls()
    backgrounds = G.build_backgrounds(meta_a)

    print(f"\nS1 {s1.n_source_rows} rows -> {s1.n_genes} genes | "
          f"S2 {s2.n_genes} | S3 {s3.n_genes} testable | "
          f"S4 tiers {[s.n_genes for s in s4]}", flush=True)
    print(f"backgrounds: " + ", ".join(f"{k}={v.n_genes}" for k, v in backgrounds.items()),
          flush=True)

    # ---- Table 1: the primary input, with its full per-gene provenance -------
    t1 = s1.detail.copy()
    ident = G.verify_identifiers(s1.genes, bridge, "S1")
    t1 = t1.merge(ident[["identifier", "hgnc_status", "resolves_to"]],
                  left_on="canonical_id", right_on="identifier", how="left").drop(
                      columns="identifier")
    sym = pd.read_csv(G.ANNOTATION / "symbol_annotation_v44.csv.gz")
    ann_cols = sym.set_index("gene_symbol")[["gene_biotype", "coarse_class", "chrom",
                                             "start", "end", "strand"]]
    t1 = t1.join(ann_cols, on="canonical_id")
    t1["in_B1_background"] = t1.canonical_id.isin(backgrounds["B1"].genes)
    for db, (tg, _m) in databases.items():
        annotated = set().union(*tg.values()) if tg else set()
        t1[f"annotated_in_{db.replace(':', '_')}"] = t1.canonical_id.isin(annotated)
    t1.to_csv(OUT / "table_01_primary_input.csv", index=False)
    (OUT / "table_01_primary_input.note.txt").write_text(s1.note + "\n", encoding="utf-8")

    # ---- Table 2: background universe summary -------------------------------
    bg_rows = []
    for bid, bg in backgrounds.items():
        row = {"background_id": bid, "label": bg.label, "n_genes": bg.n_genes,
               "rationale": bg.rationale}
        for db, (tg, _m) in databases.items():
            annotated = set().union(*tg.values()) if tg else set()
            inside = bg.genes & annotated
            row[f"{db}_genes_with_annotation"] = len(inside)
            row[f"{db}_genes_without_annotation"] = bg.n_genes - len(inside)
        bg_rows.append(row)
    pd.DataFrame(bg_rows).to_csv(OUT / "table_02_background_universe.csv", index=False)

    # -------------------------------------------------------- the ORA grid ----
    combos: list[tuple[G.GeneSet, str, str, bool]] = []
    for db in databases:
        combos.append((s1, db, "B1", False))                 # primary
    for bid in ("B2", "B4", "B3:welch_t"):                   # background sensitivity
        for db in databases:
            combos.append((s1, db, bid, False))
    for db in ("GO:BP", "GO:MF", "GO:CC"):                   # IEA-excluded GO
        combos.append((s1, db, "B1", True))
    for st in (s2, s3):                                      # input sensitivity
        for db in databases:
            combos.append((st, db, "B1", False))
    for pc in s4:                                            # machinery check
        if pc.n_genes < ora.MIN_OVERLAP:
            continue
        for db in databases:
            combos.append((pc, db, "B1", False))

    tested_all, untested_all, accounting_all = [], [], []
    for gs, db, bid, no_iea in combos:
        tg, meta = (databases_noiea if no_iea else databases)[db]
        bg = backgrounds[bid]
        label = f"{gs.set_id}{'/noIEA' if no_iea else ''}"
        tested, untested, acct = ora.run_ora(
            gs.genes, tg, bg.genes, meta,
            gene_set_id=label, database=db, background_id=bid)
        acct["evidence_filter"] = "IEA excluded" if no_iea else "all evidence codes"
        acct["n_significant"] = int(tested.significant.sum()) if len(tested) else 0
        tested_all.append(tested)
        untested_all.append(untested)
        accounting_all.append(acct)
        print(f"  {label:<24} {db:<10} {bid:<12} tested={acct['terms_tested']:<6} "
              f"sig={acct['n_significant']}", flush=True)

    tested_all = [d for d in tested_all if len(d)]
    untested_all = [d for d in untested_all if len(d)]
    tested = pd.concat(tested_all, ignore_index=True) if tested_all else pd.DataFrame()
    untested = pd.concat(untested_all, ignore_index=True) if untested_all else pd.DataFrame()
    accounting = pd.DataFrame(accounting_all)
    accounting.to_csv(OUT / "enrichment_accounting.csv", index=False)
    untested.to_csv(OUT / "untested_terms.csv.gz", index=False)

    # ------------------------------------------------------- diagnostics -----
    # Leave-one-gene-out is not enough: a seven-gene histone cluster passes it
    # while making 112 Reactome pathways look like 112 findings. See
    # scripts/enrichment/diagnostics.py for what this found and why.
    print("\ndiagnostics: term redundancy, gene-family drivers, PC-B overlap ...",
          flush=True)
    redundancy_terms, redundancy_combo = diagnostics.term_redundancy(tested)
    redundancy_combo.to_csv(OUT / "table_08c_term_redundancy.csv", index=False)
    if len(redundancy_terms):
        redundancy_terms.to_csv(OUT / "term_redundancy_per_term.csv.gz", index=False)

    families = diagnostics.load_gene_families()
    gene_set_lookup = {gs.set_id: gs for gs in [s1, s2, s3] + list(s4)}
    family_rows, subset_rows = [], []
    for (label, db, bid), d in tested.groupby(["gene_set", "database", "background"]):
        if not d.significant.any():
            continue
        base_id = label.split("/")[0]
        gs = gene_set_lookup.get(base_id)
        if gs is None:
            continue
        tg, _m = (databases_noiea if label.endswith("/noIEA") else databases)[db]
        bg = backgrounds[bid]
        family_rows.append(diagnostics.family_drivers(
            d, gs.genes, tg, bg.genes, families))
        if base_id == "S1":
            subset_rows.append(diagnostics.leave_subset_out(
                d, gs.genes, tg, bg.genes, PC_B_OVERLAP,
                subset_label="genes shared with Stage 7 PC-B (CAMP, MMP8)"))

    family = pd.concat([f for f in family_rows if len(f)], ignore_index=True) \
        if family_rows else pd.DataFrame()
    subset = pd.concat([s for s in subset_rows if len(s)], ignore_index=True) \
        if subset_rows else pd.DataFrame()
    family.to_csv(OUT / "table_08d_family_drivers.csv", index=False)
    subset.to_csv(OUT / "table_08e_leave_pcb_overlap_out.csv", index=False)

    # Fold the two new flags back into the per-term results, so a reader of any
    # database table sees them in place rather than having to join by hand.
    if len(family):
        tested = tested.merge(
            family[["gene_set", "database", "background", "term_id",
                    "dominant_family", "n_from_dominant_family", "family_share",
                    "p_adj_without_family", "single_family_driven"]],
            on=["gene_set", "database", "background", "term_id"], how="left")
    if len(redundancy_terms):
        tested = tested.merge(
            redundancy_terms[["gene_set", "database", "background", "term_id",
                              "redundancy_cluster", "gene_signature"]],
            on=["gene_set", "database", "background", "term_id"], how="left")
    if len(subset):
        tested = tested.merge(
            subset[["gene_set", "database", "background", "term_id",
                    "p_adj_after", "still_significant"]].rename(columns={
                        "p_adj_after": "p_adj_without_pcb_overlap",
                        "still_significant": "significant_without_pcb_overlap"}),
            on=["gene_set", "database", "background", "term_id"], how="left")

    # ---- Tables 3-7: the primary database tables ----------------------------
    primary_mask = tested.gene_set.eq("S1") & tested.background.eq("B1")
    for fname, db in (("table_03_go_bp.csv", "GO:BP"),
                      ("table_04_go_mf.csv", "GO:MF"),
                      ("table_05_go_cc.csv", "GO:CC"),
                      ("table_06_kegg.csv", "KEGG"),
                      ("table_07_reactome.csv", "Reactome")):
        tested[primary_mask & tested.database.eq(db)].to_csv(OUT / fname, index=False)

    # ---- Table 8: sensitivity comparison ------------------------------------
    sens = (accounting[["gene_set", "database", "background", "evidence_filter",
                        "background_genes_total", "input_genes_in_background",
                        "input_genes_with_annotation", "terms_tested",
                        "n_significant"]]
            .sort_values(["gene_set", "database", "background"]))
    # Which terms are significant anywhere, and under which combinations?
    sig = tested[tested.significant]
    if len(sig):
        recur = (sig.groupby(["database", "term_id", "term_name"])
                 .agg(n_combinations=("gene_set", "size"),
                      gene_sets=("gene_set", lambda s: ";".join(sorted(set(s)))),
                      backgrounds=("background", lambda s: ";".join(sorted(set(s)))),
                      best_p_adj=("p_adj_BH", "min"),
                      max_enrichment_ratio=("enrichment_ratio", "max"),
                      ever_single_gene_driven=("single_gene_driven",
                                               lambda s: bool(pd.Series(list(s))
                                                              .eq(True).any())))
                 .reset_index().sort_values("best_p_adj"))
    else:
        recur = pd.DataFrame(columns=["database", "term_id", "term_name",
                                      "n_combinations", "gene_sets", "backgrounds",
                                      "best_p_adj", "max_enrichment_ratio",
                                      "ever_single_gene_driven"])
    sens.to_csv(OUT / "table_08_sensitivity_comparison.csv", index=False)
    recur.to_csv(OUT / "table_08b_terms_significant_anywhere.csv", index=False)

    # ---- Table 12: unmapped / unannotated -----------------------------------
    unmapped_rows = []
    for gs in [s1, s2, s3] + list(s4):
        iv = G.verify_identifiers(gs.genes, bridge, gs.set_id)
        for db, (tg, _m) in databases.items():
            annotated = set().union(*tg.values()) if tg else set()
            for g in sorted(gs.genes - annotated):
                unmapped_rows.append({"gene_set": gs.set_id, "identifier": g,
                                      "issue": "no annotation in database",
                                      "database": db,
                                      "hgnc_status": iv.set_index("identifier")
                                      .hgnc_status.get(g, "")})
        for _, r in iv[iv.hgnc_status.ne("current_symbol")].iterrows():
            unmapped_rows.append({"gene_set": gs.set_id, "identifier": r.identifier,
                                  "issue": f"identifier status: {r.hgnc_status}",
                                  "database": "(identifier layer)",
                                  "hgnc_status": r.hgnc_status})
        for g in sorted(gs.genes - backgrounds["B1"].genes):
            unmapped_rows.append({"gene_set": gs.set_id, "identifier": g,
                                  "issue": "not in primary background B1",
                                  "database": "(background)", "hgnc_status": ""})
    pd.DataFrame(unmapped_rows).to_csv(OUT / "table_12_unmapped_unannotated.csv",
                                       index=False)

    # ---- rank-based complement ---------------------------------------------
    ranking = G.stage6_ranking(meta_a)
    rank_rows = []
    for db, (tg, meta) in databases.items():
        r = ora.run_rank_based(ranking, tg, backgrounds["B1"].genes, meta,
                               gene_set_id="ranking:welch_t_fe_z",
                               database=db, background_id="B1")
        if len(r):
            rank_rows.append(r)
            print(f"  rank-based {db:<10} tested={len(r)} sig={int(r.significant.sum())}",
                  flush=True)
    rank = pd.concat(rank_rows, ignore_index=True) if rank_rows else pd.DataFrame()
    rank.to_csv(OUT / "rank_based_enrichment.csv", index=False)

    # ---- identifier verification + resource statistics ----------------------
    pd.concat([G.verify_identifiers(gs.genes, bridge, gs.set_id)
               for gs in [s1, s2, s3] + list(s4)],
              ignore_index=True).to_csv(OUT / "identifier_verification.csv", index=False)

    stats_payload = {
        "go": go_stats, "go_no_iea": go_noiea_stats,
        "kegg": kegg_stats, "reactome": reactome_stats,
        "go_version": ontology.version, "gaf_generated": gaf_date,
        "kegg_release": kegg_release, "reactome_version": reactome_version,
        "gene_sets": {gs.set_id: {"n_genes": gs.n_genes,
                                   "n_source_rows": gs.n_source_rows,
                                   "note": gs.note}
                      for gs in [s1, s2, s3] + list(s4)},
        "backgrounds": {k: v.n_genes for k, v in backgrounds.items()},
        "n_combinations": len(combos),
        "n_significant_rows": int(tested.significant.sum()) if len(tested) else 0,
    }
    (OUT / "annotation_mapping_statistics.json").write_text(
        json.dumps(stats_payload, indent=2, default=str), encoding="utf-8")

    tested.to_csv(OUT / "enrichment_all_results.csv.gz", index=False)

    n_sig = int(tested.significant.sum()) if len(tested) else 0
    print(f"\n{'=' * 70}")
    print(f"combinations run: {len(combos)}   terms tested: "
          f"{int(accounting.terms_tested.sum())}")
    print(f"terms reaching BH < {ora.ALPHA} anywhere: {n_sig}")
    if n_sig == 0:
        print("NO term survives multiple-testing correction in any combination.")
    else:
        cols = ["gene_set", "database", "background", "term_id", "term_name",
                "n_input_genes", "enrichment_ratio", "p_raw", "p_adj_BH",
                "single_gene_driven"]
        print(tested[tested.significant][cols].to_string(index=False))
    print(f"elapsed {time.time() - t_start:.1f}s   ->  {OUT}")


if __name__ == "__main__":
    main()
