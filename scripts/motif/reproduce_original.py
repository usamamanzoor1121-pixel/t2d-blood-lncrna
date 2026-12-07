#!/usr/bin/env python3
"""
reproduce_original.py — Track A: can the submitted motif result be reproduced?

WHAT THIS RUNS. The original code path, loaded from `04_motif_analysis.py`
itself: the original MEME parser, the original `scan_sequence`, the original
0.85 threshold and the original top-10-per-gene truncation, over the original
nine genes at the original coordinates. The only deliberate change is where the
sequence comes from - the cache, seeded from the three FASTAs the original run
saved and otherwise re-fetched from the same Ensembl endpoint - because six of
nine promoter sequences were never written to disk (audit section 3).

IT ALSO TESTS THE AUDIT'S TIE-BREAK HYPOTHESIS. 86 of the 90 originally reported
rows score exactly 1.0, so `sorted(key=-score)` cannot be ranking them. If the
retained motifs are the first N qualifying motifs in MEME-file order, then which
motifs reached the manuscript's Table 3 was decided by file ordering rather than
by evidence. That is checked explicitly, per gene, and reported either way.

Outputs (results/revised/stage9/):
    trackA_reproduction.tsv          per original row: matched / missing / new
    trackA_per_gene.tsv              per gene: qualifying counts, tie-break check
    trackA_all_qualifying_motifs.tsv every motif clearing 0.85, not just the top 10

Usage:  python3 scripts/motif/reproduce_original.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import motif_core as MC  # noqa: E402
import promoter_sequences as PS  # noqa: E402

REF = Path("data/reference")
OUT = Path("results/revised/stage9")
ORIGINAL_CSV = Path("data/tables/promoter_motif_hits.csv")

THRESHOLD = 0.85
TOP_N = 10


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    coords = json.loads((REF / "motif_gene_coords.json").read_text())
    seeded = PS.seed_cache_from_original_fastas(coords)
    if seeded:
        print(f"cache seeded from the original run's saved FASTAs: {seeded}")

    # The original parser, so even motif order is the original's.
    motifs = MC.parse_meme_original()
    motif_order = list(motifs)                      # MEME-file order
    print(f"motifs: {len(motifs)} (parsed by the original parser)")

    intervals, missing_seq = {}, []
    for gene, info in coords.items():
        iv = PS.interval_from_record(gene, info["seq_region_name"], info["start"],
                                     info["end"], info["strand"], "ensembl_gene")
        seq = PS.read_cached(iv)
        if seq is None:
            missing_seq.append(gene)
        else:
            intervals[gene] = (iv, seq)

    if missing_seq:
        print(f"\nnot in cache, fetching from Ensembl REST: {missing_seq}")
        import requests
        sess = requests.Session()
        for gene in missing_seq:
            info = coords[gene]
            iv = PS.interval_from_record(gene, info["seq_region_name"],
                                         info["start"], info["end"],
                                         info["strand"], "ensembl_gene")
            seq, status = PS.fetch_interval(iv, sess)
            print(f"  {gene:<12} {iv.region:<28} {status}")
            if seq is not None:
                intervals[gene] = (iv, seq)

    absent = sorted(set(coords) - set(intervals))
    if absent:
        print(f"\nSEQUENCE UNAVAILABLE for {absent} - these genes cannot be "
              f"reproduced and are reported as such, not skipped.")

    # ---------------------------------------------------------- scan ---------
    per_gene_rows, qualifying_rows, reproduced_rows = [], [], []
    for gene in sorted(intervals):
        iv, seq = intervals[gene]
        # Original scan, original order.
        scored = []
        for name in motif_order:
            raw, frac, pos, strand = MC.scan_original(seq, motifs[name])
            if frac >= THRESHOLD:
                scored.append({"gene": gene, "motif": name,
                               "tf": name.split("_")[0],
                               "score_frac_of_max": round(frac, 3),
                               "position": pos, "strand": strand,
                               "meme_file_rank": motif_order.index(name)})
        # The original's exact retention rule.
        retained = sorted(scored, key=lambda x: -x["score_frac_of_max"])[:TOP_N]

        # Tie-break hypothesis: are the retained motifs simply the first TOP_N
        # qualifying motifs in MEME-file order?
        first_n_in_file_order = [r["motif"] for r in scored[:TOP_N]]
        tie_break_is_file_order = (
            [r["motif"] for r in retained] == first_n_in_file_order)
        n_saturated = sum(1 for r in scored if r["score_frac_of_max"] >= 0.9995)

        per_gene_rows.append({
            "gene": gene, "region": iv.region, "tss": iv.tss,
            "tss_source": iv.tss_source, "sequence_length_bp": len(seq),
            "gc_fraction": round(MC.gc_fraction(seq), 4),
            "n_motifs_in_database": len(motifs),
            "n_motifs_above_threshold": len(scored),
            "pct_database_above_threshold": round(100 * len(scored) / len(motifs), 1),
            "n_motifs_at_score_1.0": n_saturated,
            "n_retained_by_original_rule": len(retained),
            "retained_selected_by_meme_file_order": tie_break_is_file_order,
        })
        for r in scored:
            qualifying_rows.append({**r, "retained_in_original_top10":
                                    r["motif"] in {x["motif"] for x in retained}})
        reproduced_rows.extend(retained)

    repro = pd.DataFrame(reproduced_rows)
    per_gene = pd.DataFrame(per_gene_rows)
    qualifying = pd.DataFrame(qualifying_rows)

    # ------------------------------------------------- compare to original ---
    orig = pd.read_csv(ORIGINAL_CSV)
    key = ["gene", "motif"]
    merged = orig.merge(repro, on=key, how="outer", suffixes=("_original", "_rerun"),
                        indicator=True)
    merged["status"] = merged._merge.map({
        "both": "matched", "left_only": "missing_in_rerun",
        "right_only": "new_in_rerun"})
    same_score = merged.status.eq("matched") & (
        merged.score_frac_of_max_original.round(3)
        == merged.score_frac_of_max_rerun.round(3))
    same_pos = merged.status.eq("matched") & (
        merged.position_original == merged.position_rerun)
    merged["score_identical"] = same_score
    merged["position_identical"] = same_pos
    merged = merged.drop(columns="_merge").sort_values(["gene", "motif"])

    n_matched = int((merged.status == "matched").sum())
    n_missing = int((merged.status == "missing_in_rerun").sum())
    n_new = int((merged.status == "new_in_rerun").sum())
    n_score_ok = int(merged.score_identical.sum())
    n_pos_ok = int(merged.position_identical.sum())

    if n_missing == 0 and n_new == 0 and n_score_ok == n_matched \
            and n_pos_ok == n_matched:
        verdict = "EXACT REPRODUCTION"
    elif n_matched and not absent:
        verdict = "PARTIAL REPRODUCTION"
    elif absent:
        verdict = "NOT EVALUABLE for some genes (sequence unavailable)"
    else:
        verdict = "NOT REPRODUCED"

    merged.to_csv(OUT / "trackA_reproduction.tsv", sep="\t", index=False)
    per_gene.to_csv(OUT / "trackA_per_gene.tsv", sep="\t", index=False)
    qualifying.sort_values(["gene", "meme_file_rank"]).to_csv(
        OUT / "trackA_all_qualifying_motifs.tsv", sep="\t", index=False)

    # ------------------------------------------------------------ report -----
    print(f"\n{'=' * 74}")
    print(f"TRACK A VERDICT: {verdict}")
    print(f"  original rows {len(orig)}, re-run rows {len(repro)}")
    print(f"  matched {n_matched} | missing {n_missing} | new {n_new}")
    print(f"  of matched: identical score {n_score_ok}, identical position {n_pos_ok}")
    print(f"\nper gene:")
    print(per_gene[["gene", "sequence_length_bp", "n_motifs_above_threshold",
                    "pct_database_above_threshold", "n_motifs_at_score_1.0",
                    "retained_selected_by_meme_file_order"]].to_string(index=False))
    tb = per_gene.retained_selected_by_meme_file_order
    print(f"\nTIE-BREAK: the original top-10 equals the first 10 qualifying "
          f"motifs in MEME-file order for {int(tb.sum())} of {len(tb)} genes.")
    print(f"Across all genes, {len(qualifying)} motif-gene pairs clear "
          f"{THRESHOLD}; the original reported {len(orig)}.")
    print(f"\nwrote -> {OUT}/trackA_*.tsv")


if __name__ == "__main__":
    main()
