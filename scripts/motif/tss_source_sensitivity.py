#!/usr/bin/env python3
"""
tss_source_sensitivity.py — does the choice of TSS source change the answer?

WHY THIS EXISTS. The manuscript's Methods §2.6 says the promoter window was
taken around "the GENCODE-annotated transcription start site". It was not: the
coordinates came from an Ensembl REST **gene-level** lookup cached in
`data/reference/motif_gene_coords.json` (audit §4.3.3). That would be a
bookkeeping error rather than a scientific one if the two sources agreed - so
this script measures whether they do, for the genes the original actually
scanned.

It compares, per gene, the Ensembl gene-level TSS the original used against the
GENCODE v44 gene-level TSS the Methods describe, and counts how many of the 769
HOCOMOCO motifs clear the original's 0.85 threshold in each window. A gene
whose GENCODE window has never been fetched is reported as such, not skipped.

Reads only the sequence cache; writes
`results/revised/stage9/tss_source_sensitivity.tsv`.

Usage:  python3 scripts/motif/tss_source_sensitivity.py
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

OUT = Path("results/revised/stage9")
COORDS = Path("data/reference/motif_gene_coords.json")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    coords = json.loads(COORDS.read_text())
    genes = sorted(coords)
    recs = PS.cached_tss_records(set(genes))
    motifs = MC.parse_meme_original()

    rows = []
    for g in genes:
        e = coords[g]
        r = recs.get(g, {})
        e_iv = PS.interval_from_record(g, e["seq_region_name"], e["start"],
                                       e["end"], e["strand"], "ensembl_gene")
        row = {"gene": g, "ensembl_tss": e_iv.tss,
               "ensembl_region": e_iv.region,
               "gencode_tss": r.get("gene_start" if r.get("strand") == 1
                                    else "gene_end", "") if r else "",
               "tss_delta_bp": "", "gencode_region": "",
               "n_motifs_ensembl_window": "", "n_motifs_gencode_window": "",
               "pct_change": "", "note": ""}

        se = PS.read_cached(e_iv)
        row["n_motifs_ensembl_window"] = (
            sum(1 for v in MC.max_score_fractions(se, motifs).values()
                if v >= MC.DEFAULT_THRESHOLD) if se else "")
        if not se:
            row["note"] = "Ensembl-window sequence not cached"

        if r and "gene_start" in r:
            g_iv = PS.interval_from_record(g, r["chrom"], r["gene_start"],
                                           r["gene_end"], r["strand"],
                                           "gencode_gene")
            row["gencode_tss"] = g_iv.tss
            row["tss_delta_bp"] = g_iv.tss - e_iv.tss
            row["gencode_region"] = g_iv.region
            sg = PS.read_cached(g_iv)
            if sg:
                n = sum(1 for v in MC.max_score_fractions(sg, motifs).values()
                        if v >= MC.DEFAULT_THRESHOLD)
                row["n_motifs_gencode_window"] = n
                if row["n_motifs_ensembl_window"]:
                    ne = row["n_motifs_ensembl_window"]
                    row["pct_change"] = round(100 * (n - ne) / ne, 1)
            else:
                row["note"] = ((row["note"] + "; ") if row["note"] else "") + \
                    "GENCODE-window sequence not cached (not fetched for this gene)"
        else:
            row["note"] = ((row["note"] + "; ") if row["note"] else "") + \
                "no GENCODE v44 gene record"
        rows.append(row)

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "tss_source_sensitivity.tsv", sep="\t", index=False)
    print(df.to_string(index=False))

    cmp = df[(df.n_motifs_gencode_window != "") & (df.n_motifs_ensembl_window != "")]
    if len(cmp):
        same = cmp[cmp.tss_delta_bp == 0]
        diff = cmp[cmp.tss_delta_bp != 0]
        print(f"\ncomparable genes: {len(cmp)}")
        print(f"  identical TSS in both sources: {len(same)} "
              f"- motif counts identical in all: "
              f"{bool((same.n_motifs_ensembl_window == same.n_motifs_gencode_window).all())}")
        if len(diff):
            print(f"  TSS differs: {len(diff)}")
            for _, x in diff.iterrows():
                print(f"    {x['gene']}: {int(x['tss_delta_bp']):+d} bp -> "
                      f"{int(x['n_motifs_ensembl_window'])} vs "
                      f"{int(x['n_motifs_gencode_window'])} motifs "
                      f"({float(x['pct_change']):+.1f}%)")
    print(f"\nwrote -> {OUT}/tss_source_sensitivity.tsv")


if __name__ == "__main__":
    main()
