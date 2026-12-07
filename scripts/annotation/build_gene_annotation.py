#!/usr/bin/env python3
"""
build_gene_annotation.py
========================
Builds the biotype- and sub-biotype-aware gene annotation table the Medvedeva
review requires (item 6 "Candidates are post hoc and biotype-blind"; Phase 1.4
"Annotate every list by GENCODE biotype and sub-biotype. Record protein-coding,
lncRNA (antisense / intergenic / intronic / sense-overlapping), pseudogene, and
other").

Why sub-biotypes must be DERIVED, not read off. GENCODE collapsed the former
`antisense`, `lincRNA`, `sense_intronic` and `sense_overlapping` gene biotypes
into a single `lncRNA` biotype years before v44, so v44 has no sub-biotype field
to read: all 19,000-odd lncRNA loci share one label. The sub-class the review asks
for is therefore re-derived here from genomic context against protein-coding loci,
using the same definitions the retired GENCODE classes used:

  intergenic        no overlap with any protein-coding gene span   (the old lincRNA)
  antisense         overlaps a protein-coding gene on the OPPOSITE strand
  sense_intronic    inside a protein-coding gene on the SAME strand, no exon overlap
  sense_overlapping overlaps a protein-coding EXON on the SAME strand

`divergent` is reported as an additional flag (not a competing class): the lncRNA's
TSS lies within DIVERGENT_WINDOW bp of a protein-coding TSS on the opposite strand,
i.e. a shared bidirectional promoter.

A second, separate problem this script exists to surface. The original pipeline
assigns one biotype per gene SYMBOL via
`df.drop_duplicates(subset="gene_symbol")`, which keeps whichever record appears
first in the GTF. In GENCODE v44, 343 symbols carry more than one gene record and
**249 carry records with conflicting biotypes** - so for those symbols the
published biotype is an artefact of GTF line order. 228 of them entered the
published meta-analysis, including SIGLEC17P, the manuscript's own named lncRNA
candidate, which is simultaneously an `lncRNA` record (chr19:51,167,328-51,173,524)
and a `transcribed_unprocessed_pseudogene` record (chr19:51,167,338-51,167,883)
nested inside it. This script never silently picks one: ambiguous symbols are
flagged and all competing biotypes retained.

Inputs : data/reference/gencode.v44.annotation.gtf.gz
Outputs: results/revised/annotation/gene_annotation_v44.csv.gz  (per gene record)
         results/revised/annotation/symbol_annotation_v44.csv.gz (per symbol, with
             ambiguity flags - this is the table downstream analyses should join on,
             because every expression matrix in this project is symbol-indexed)
         results/revised/annotation/annotation_summary.txt
"""
from __future__ import annotations

import gzip
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

GTF = Path("data/reference/gencode.v44.annotation.gtf.gz")
OUT = Path("results/revised/annotation")
DIVERGENT_WINDOW = 2000     # bp, shared-bidirectional-promoter window

GID = re.compile(r'gene_id "([^"]+)"')
GNAME = re.compile(r'gene_name "([^"]+)"')
GTYPE = re.compile(r'gene_type "([^"]+)"')
TAG = re.compile(r'tag "([^"]+)"')
LEVEL = re.compile(r"level (\d+)")
HGNC = re.compile(r'hgnc_id "([^"]+)"')

PSEUDOGENE_RE = re.compile(r"pseudogene", re.I)
NONCODING_FOR_SUBCLASS = {"lncRNA"}


def parse_gtf():
    """One pass: gene records, plus protein-coding exon intervals per (chrom, strand)."""
    genes = []
    pc_exons: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    pc_gene_ids: set[str] = set()

    with gzip.open(GTF, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 9)
            if len(f) < 9:
                continue
            feat = f[2]
            if feat == "gene":
                attrs = f[8]
                gid_full = GID.search(attrs).group(1)
                gtype = GTYPE.search(attrs).group(1)
                gname = GNAME.search(attrs)
                lvl = LEVEL.search(attrs)
                hg = HGNC.search(attrs)
                genes.append({
                    "gene_id": gid_full.split(".")[0],
                    "gene_id_versioned": gid_full,
                    "gene_symbol": gname.group(1) if gname else "",
                    "gene_biotype": gtype,
                    "chrom": f[0],
                    "start": int(f[3]),
                    "end": int(f[4]),
                    "strand": f[6],
                    "level": lvl.group(1) if lvl else "",
                    "hgnc_id": hg.group(1) if hg else "",
                    "tags": ";".join(TAG.findall(attrs)),
                })
                if gtype == "protein_coding":
                    pc_gene_ids.add(gid_full)
            elif feat == "exon":
                attrs = f[8]
                if GTYPE.search(attrs).group(1) == "protein_coding":
                    pc_exons[(f[0], f[6])].append((int(f[3]), int(f[4])))

    return pd.DataFrame(genes), pc_exons


def merge_intervals(iv: list[tuple[int, int]]) -> np.ndarray:
    """Merge overlapping intervals; returns Nx2 sorted array."""
    if not iv:
        return np.zeros((0, 2), dtype=np.int64)
    a = np.array(sorted(iv), dtype=np.int64)
    out = [a[0].tolist()]
    for s, e in a[1:]:
        if s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return np.array(out, dtype=np.int64)


def any_overlap(arr: np.ndarray, start: int, end: int) -> bool:
    if arr.shape[0] == 0:
        return False
    return bool(np.any((arr[:, 0] <= end) & (arr[:, 1] >= start)))


def classify(genes: pd.DataFrame, pc_exons) -> pd.DataFrame:
    pc = genes[genes.gene_biotype == "protein_coding"]
    # Per (chrom, strand): protein-coding gene spans, and merged PC exon intervals.
    pc_spans = {k: np.array(v[["start", "end"]], dtype=np.int64)
                for k, v in pc.groupby(["chrom", "strand"])}
    pc_tss = {}
    for k, v in pc.groupby(["chrom", "strand"]):
        tss = np.where(v["strand"].to_numpy() == "+", v["start"].to_numpy(), v["end"].to_numpy())
        pc_tss[k] = tss.astype(np.int64)
    pc_exon_merged = {k: merge_intervals(v) for k, v in pc_exons.items()}

    sub, divergent = [], []
    opposite = {"+": "-", "-": "+"}

    for row in genes.itertuples(index=False):
        bt = row.gene_biotype
        if bt == "protein_coding":
            sub.append("protein_coding")
            divergent.append(False)
            continue
        if PSEUDOGENE_RE.search(bt):
            # GENCODE's own pseudogene biotypes are already sub-classified
            # (processed / unprocessed / transcribed_* / unitary / polymorphic);
            # they are kept verbatim rather than re-derived.
            sub.append(bt)
            divergent.append(False)
            continue
        if bt not in NONCODING_FOR_SUBCLASS:
            sub.append("other_" + bt)
            divergent.append(False)
            continue

        same_key = (row.chrom, row.strand)
        opp_key = (row.chrom, opposite.get(row.strand, "+"))
        same_span = pc_spans.get(same_key, np.zeros((0, 2), dtype=np.int64))
        opp_span = pc_spans.get(opp_key, np.zeros((0, 2), dtype=np.int64))

        hit_same = any_overlap(same_span, row.start, row.end)
        hit_opp = any_overlap(opp_span, row.start, row.end)

        if hit_same:
            exon_arr = pc_exon_merged.get(same_key, np.zeros((0, 2), dtype=np.int64))
            cls = "sense_overlapping" if any_overlap(exon_arr, row.start, row.end) else "sense_intronic"
        elif hit_opp:
            cls = "antisense"
        else:
            cls = "intergenic"
        sub.append(cls)

        # divergent flag: this lncRNA's TSS near a PC TSS on the opposite strand
        my_tss = row.start if row.strand == "+" else row.end
        opp_tss = pc_tss.get(opp_key, np.zeros(0, dtype=np.int64))
        divergent.append(bool(opp_tss.size and
                              np.any(np.abs(opp_tss - my_tss) <= DIVERGENT_WINDOW)))

    genes = genes.copy()
    genes["sub_biotype"] = sub
    genes["divergent_promoter"] = divergent
    genes["length_bp"] = genes["end"] - genes["start"]
    # Coarse class for biotype-separated reporting (review Phase 5.1 / 6.2)
    def coarse(bt):
        if bt == "protein_coding":
            return "protein_coding"
        if bt == "lncRNA":
            return "lncRNA"
        if PSEUDOGENE_RE.search(bt):
            return "pseudogene"
        return "other"
    genes["coarse_class"] = genes["gene_biotype"].map(coarse)
    return genes


def collapse_to_symbols(genes: pd.DataFrame) -> pd.DataFrame:
    """One row per gene SYMBOL, with explicit ambiguity flags.

    Every expression matrix in this project is symbol-indexed (01_parse_cohorts.py
    collapses transcript/Ensembl IDs to symbols by summing), so this is the table
    downstream analyses must join on. Where a symbol carries several GENCODE gene
    records, nothing is silently chosen: all competing values are retained.
    """
    rows = []
    for sym, g in genes[genes.gene_symbol != ""].groupby("gene_symbol"):
        biotypes = sorted(set(g.gene_biotype))
        subs = sorted(set(g.sub_biotype))
        coarse = sorted(set(g.coarse_class))
        rows.append({
            "gene_symbol": sym,
            "n_gencode_records": len(g),
            "biotype_ambiguous": len(biotypes) > 1,
            "coarse_class_ambiguous": len(coarse) > 1,
            "gene_biotype": biotypes[0] if len(biotypes) == 1 else "|".join(biotypes),
            "sub_biotype": subs[0] if len(subs) == 1 else "|".join(subs),
            "coarse_class": coarse[0] if len(coarse) == 1 else "|".join(coarse),
            "gene_ids": ";".join(g.gene_id),
            "chrom": ";".join(sorted(set(g.chrom))),
            "start": int(g.start.min()),
            "end": int(g.end.max()),
            "strand": ";".join(sorted(set(g.strand))),
            "max_length_bp": int(g.length_bp.max()),
            "divergent_promoter": bool(g.divergent_promoter.any()),
            "hgnc_id": ";".join(sorted({h for h in g.hgnc_id if h})),
            "tags": ";".join(sorted({t for ts in g.tags for t in ts.split(";") if t})),
        })
    return pd.DataFrame(rows)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    print(f"parsing {GTF} ...")
    genes, pc_exons = parse_gtf()
    print(f"  {len(genes):,} gene records; "
          f"{sum(len(v) for v in pc_exons.values()):,} protein-coding exon records")

    genes = classify(genes, pc_exons)
    symbols = collapse_to_symbols(genes)

    genes.to_csv(OUT / "gene_annotation_v44.csv.gz", index=False, compression="gzip")
    symbols.to_csv(OUT / "symbol_annotation_v44.csv.gz", index=False, compression="gzip")

    lines = []
    def emit(s=""):
        print(s)
        lines.append(s)

    emit("=" * 92)
    emit("GENCODE v44 ANNOTATION SUMMARY")
    emit("=" * 92)
    emit(f"gene records                 : {len(genes):,}")
    emit(f"unique gene symbols          : {len(symbols):,}")
    emit(f"symbols with >1 record       : {int((symbols.n_gencode_records > 1).sum()):,}")
    emit(f"symbols w/ conflicting biotype: {int(symbols.biotype_ambiguous.sum()):,}")
    emit("")
    emit("records by coarse class:")
    for k, v in genes.coarse_class.value_counts().items():
        emit(f"  {k:<16} {v:>7,}")
    emit("")
    emit("lncRNA sub-biotype distribution (DERIVED from genomic context):")
    lnc = genes[genes.coarse_class == "lncRNA"]
    for k, v in lnc.sub_biotype.value_counts().items():
        emit(f"  {k:<20} {v:>7,}  ({100*v/len(lnc):5.1f}%)")
    emit(f"  [of which flagged divergent_promoter: "
         f"{int(lnc.divergent_promoter.sum()):,} ({100*lnc.divergent_promoter.mean():.1f}%)]")
    emit("")
    emit("pseudogene sub-biotypes (GENCODE's own, kept verbatim):")
    pg = genes[genes.coarse_class == "pseudogene"]
    for k, v in pg.sub_biotype.value_counts().head(12).items():
        emit(f"  {k:<40} {v:>7,}")

    # --- the named candidates from the original manuscript --------------------
    named = ["EPHA2", "TPCN1", "ZBED3", "GABPB1-AS1", "SIGLEC17P", "LINC02044",
             "ENSG00000261799", "H2AFY", "LAS1L", "TM9SF4"]
    emit("")
    emit("=" * 92)
    emit("THE ORIGINAL MANUSCRIPT'S CANDIDATES, RE-ANNOTATED")
    emit("=" * 92)
    show = symbols[symbols.gene_symbol.isin(named)][
        ["gene_symbol", "coarse_class", "gene_biotype", "sub_biotype",
         "n_gencode_records", "biotype_ambiguous", "divergent_promoter",
         "chrom", "strand", "max_length_bp"]]
    emit(show.to_string(index=False))

    (OUT / "annotation_summary.txt").write_text("\n".join(lines), encoding="utf-8")
    print(f"\nwrote {OUT / 'gene_annotation_v44.csv.gz'}")
    print(f"wrote {OUT / 'symbol_annotation_v44.csv.gz'}")
    print(f"wrote {OUT / 'annotation_summary.txt'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
