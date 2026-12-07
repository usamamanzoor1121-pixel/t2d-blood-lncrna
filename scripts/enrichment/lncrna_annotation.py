#!/usr/bin/env python3
"""
lncrna_annotation.py — descriptive annotation of the lncRNA candidates.

WHY THIS IS NOT AN ENRICHMENT ANALYSIS. docs/stage8_design.md §5 fixes the
reason in advance, and the measured facts behind it are: exactly one lncRNA in
the whole project is "moderately stable" to leave-one-cohort-out (BAIAP2-DT);
984 lncRNAs are evaluable at k>=3 cohorts but only 94 across all seven; and
GO/KEGG/Reactome coverage of lncRNAs is sparse and mostly inferential. Running a
protein-coding over-representation machine over a handful of lncRNAs would
manufacture a narrative out of annotation bias, so it is not run.

WHAT IS REPORTED INSTEAD. Genomic facts that are actually known, each traceable
to a named local resource: GENCODE v44 coordinates, strand, biotype and
sub-biotype; transcript identifiers; the nearest protein-coding gene and the
distance to it; the genomic relationship; this project's own whole-blood
measurability; and the Stage 6/7 statistics already computed.

THE RULE THIS FILE EXISTS TO ENFORCE. Proximity is not function. A nearest-gene
relationship is a coordinate fact. It is never written down as a regulatory
claim, and no candidate is called a biomarker. Where evidence is absent, the
table says absent rather than leaving a suggestive blank.
"""
from __future__ import annotations

import gzip
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd

RESULTS = Path("results/revised")
ANNOTATION = RESULTS / "annotation"
META = RESULTS / "meta_analysis"
STAGE7 = RESULTS / "stage7"
REFERENCE = Path("data/reference")
OUT = RESULTS / "stage8"

#: Candidates covered, and why each is here. Fixed in the design document.
#: ZBED3 is PROTEIN-CODING and is included only because the manuscript carried
#: it alongside the non-coding candidates; it is labelled for what it is.
CANDIDATE_REASONS = {
    "BAIAP2-DT": "Stage 7: the only moderately stable lncRNA in any track",
    "GABPB1-AS1": "original manuscript candidate; Stage 7: cohort-dependent (2 of 7)",
    "LINC00963": "Stage 7: cohort-dependent lncRNA (4 of 7)",
    "TAPT1-AS1": "Stage 7: cohort-dependent lncRNA (2 of 7)",
    "SNHG19": "Stage 6/7 candidate-tracked lncRNA; inconclusive",
    "LINC02044": "original manuscript candidate; not in the revised gene universe",
    "ENSG00000261799": "original manuscript candidate (rank 2); unnamed locus, PBMC-dependent",
    "SIGLEC17P": "original manuscript candidate; biotype-ambiguous lncRNA|pseudogene",
    "ZBED3": "original manuscript candidate; PROTEIN-CODING, not an lncRNA",
}

_ATTR = re.compile(r'(\S+) "([^"]*)"')


def gtf_transcripts(gene_names: set[str],
                    gtf: Path | str = REFERENCE / "gencode.v44.annotation.gtf.gz",
                    ) -> dict[str, list[dict]]:
    """Transcript records for the named genes, streamed from the GENCODE GTF.

    Streamed rather than loaded: the GTF is ~49 MB compressed and this machine
    has 16 GB of RAM shared with everything else (DEVELOPMENT.md).
    """
    want = set(gene_names)
    out: dict[str, list[dict]] = defaultdict(list)
    with gzip.open(gtf, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "transcript":
                continue
            attrs = dict(_ATTR.findall(f[8]))
            name = attrs.get("gene_name") or attrs.get("gene_id", "").split(".")[0]
            gid = attrs.get("gene_id", "").split(".")[0]
            key = name if name in want else (gid if gid in want else None)
            if key is None:
                continue
            out[key].append({
                "transcript_id": attrs.get("transcript_id", ""),
                "transcript_name": attrs.get("transcript_name", ""),
                "transcript_type": attrs.get("transcript_type", ""),
                "level": attrs.get("level", ""),
                "tsl": attrs.get("transcript_support_level", ""),
                "tags": attrs.get("tag", ""),
                "start": int(f[3]), "end": int(f[4]),
            })
    return dict(out)


def nearest_protein_coding(genes: pd.DataFrame, chrom: str, start: int, end: int,
                           strand: str, exclude_ids: set[str]) -> dict:
    """Nearest protein-coding gene to one locus, as a coordinate fact only.

    Distance is 0 when the loci overlap. `relationship` is derived from overlap
    and relative orientation and is deliberately conservative: without
    exon-level analysis "intronic" cannot be distinguished from other
    same-strand containment, so that case is reported as `intragenic_same_strand`
    rather than guessed.
    """
    pc = genes[genes.gene_biotype.eq("protein_coding") & genes.chrom.eq(chrom)
               & ~genes.gene_id.isin(exclude_ids)]
    if pc.empty:
        return {"nearest_protein_coding_gene": "", "nearest_gene_id": "",
                "distance_bp": pd.NA, "nearest_gene_strand": "",
                "relationship": "no protein-coding gene on this contig"}

    overlap = (pc.start <= end) & (pc.end >= start)
    if overlap.any():
        cands = pc[overlap].copy()
        # Prefer the gene that contains the locus most completely.
        cands["shared"] = (cands[["end"]].min(axis=1).clip(upper=end)
                           - cands[["start"]].max(axis=1).clip(lower=start))
        hit = cands.sort_values("shared", ascending=False).iloc[0]
        if hit.strand != strand:
            rel = "antisense (overlapping, opposite strand)"
        elif hit.start <= start and hit.end >= end:
            rel = "intragenic_same_strand (contained; intronic not resolved)"
        else:
            rel = "overlapping, same strand"
        dist = 0
    else:
        up = pc[pc.end < start]
        dn = pc[pc.start > end]
        best, dist = None, None
        if len(up):
            u = up.loc[up.end.idxmax()]
            best, dist = u, int(start - u.end)
        if len(dn):
            d = dn.loc[dn.start.idxmin()]
            dd = int(d.start - end)
            if dist is None or dd < dist:
                best, dist = d, dd
        hit = best
        # Divergent = head-to-head within 2 kb, the window Stage 3 used for its
        # own divergent_promoter flag.
        head_to_head = (
            (hit.end < start and hit.strand == "-" and strand == "+") or
            (hit.start > end and hit.strand == "+" and strand == "-"))
        rel = ("divergent (head-to-head, <2 kb)"
               if head_to_head and dist is not None and dist <= 2000
               else "intergenic")
    return {"nearest_protein_coding_gene": hit.gene_symbol,
            "nearest_gene_id": hit.gene_id,
            "distance_bp": dist,
            "nearest_gene_strand": hit.strand,
            "relationship": rel}


def build_table(external: pd.DataFrame | None = None) -> pd.DataFrame:
    """One descriptive row per candidate. Nothing is inferred beyond coordinates."""
    genes = pd.read_csv(ANNOTATION / "gene_annotation_v44.csv.gz")
    sym = pd.read_csv(ANNOTATION / "symbol_annotation_v44.csv.gz")
    coverage = pd.read_csv(META / "gene_cohort_coverage.csv.gz")
    harm = pd.read_csv(ANNOTATION / "symbol_harmonisation_map.csv")
    cls = pd.read_csv(STAGE7 / "stability_classification.csv.gz")
    hgnc = pd.read_csv(REFERENCE / "hgnc_complete_set.txt", sep="\t", dtype=str,
                       low_memory=False)
    hgnc = hgnc[hgnc.status.eq("Approved")].set_index("symbol")

    transcripts = gtf_transcripts(set(CANDIDATE_REASONS))
    cov = coverage.set_index("canonical_id")
    ext = (external.set_index("gene") if external is not None and len(external)
           else None)

    rows = []
    for cand, reason in CANDIDATE_REASONS.items():
        rec = genes[(genes.gene_symbol == cand) | (genes.gene_id == cand)]
        s = sym[sym.gene_symbol == cand]
        tx = transcripts.get(cand, [])

        row: dict = {
            "candidate": cand,
            "why_included": reason,
            "harmonised_identifier": cand,
            "current_gene_symbol": cand if cand in hgnc.index else (
                rec.gene_symbol.iloc[0] if len(rec) and isinstance(
                    rec.gene_symbol.iloc[0], str) else "(no HGNC symbol)"),
            "hgnc_id": hgnc.hgnc_id.get(cand, ""),
            "n_gencode_records": int(len(rec)),
        }

        if len(rec):
            r0 = rec.iloc[0]
            row.update({
                "gene_id": ";".join(sorted(set(rec.gene_id))),
                "chrom": r0.chrom,
                "start": int(rec.start.min()),
                "end": int(rec.end.max()),
                "strand": ";".join(sorted(set(rec.strand))),
                "locus": f"{r0.chrom}:{int(rec.start.min()):,}-{int(rec.end.max()):,}",
                "length_bp": int(rec.end.max() - rec.start.min()),
                "gene_biotype": ";".join(sorted(set(rec.gene_biotype))),
                "sub_biotype": ";".join(sorted(set(rec.sub_biotype.dropna().astype(str)))),
                "gencode_level": ";".join(sorted(set(rec.level.astype(str)))),
                "gencode_tags": ";".join(sorted(
                    {t for t in rec.tags.dropna().astype(str) if t})),
                "divergent_promoter_stage3": bool(rec.divergent_promoter.any()),
            })
            row.update(nearest_protein_coding(
                genes, r0.chrom, int(rec.start.min()), int(rec.end.max()),
                r0.strand, set(rec.gene_id)))
        else:
            row.update({
                "gene_id": "", "chrom": "", "start": pd.NA, "end": pd.NA,
                "strand": "", "locus": "(no GENCODE v44 record)",
                "length_bp": pd.NA, "gene_biotype": "", "sub_biotype": "",
                "gencode_level": "", "gencode_tags": "",
                "divergent_promoter_stage3": False,
                "nearest_protein_coding_gene": "", "nearest_gene_id": "",
                "distance_bp": pd.NA, "nearest_gene_strand": "",
                "relationship": "not determinable (no GENCODE v44 record)",
            })

        row["biotype_ambiguous_stage3"] = bool(
            s.biotype_ambiguous.any()) if len(s) else False
        row["n_transcripts_gencode_v44"] = len(tx)
        row["transcript_ids"] = ";".join(sorted(t["transcript_id"] for t in tx))
        row["transcript_support_levels"] = ";".join(sorted(
            {t["tsl"] for t in tx if t["tsl"]})) or "not stated"

        # This project's own whole-blood expression evidence.
        if cand in cov.index:
            c = cov.loc[cand]
            row["measured_n_cohorts"] = int(c.n_cohorts_measured)
            row["measured_n_whole_blood_cohorts"] = int(c.n_whole_blood_cohorts_measured)
            row["cohorts_measuring"] = c.cohorts
            row["mapping_statuses"] = c.mapping_statuses
        else:
            row["measured_n_cohorts"] = 0
            row["measured_n_whole_blood_cohorts"] = 0
            row["cohorts_measuring"] = ""
            row["mapping_statuses"] = "not present in the revised gene universe"

        h = harm[harm.analysed_symbol.eq(cand)]
        row["harmonisation_status"] = (h.resolution_status.iloc[0] if len(h)
                                       else "not renamed")

        # Stage 7 stability, best (lowest padj) row across methods, unadj model.
        st = cls[cls.canonical_id.eq(cand) & cls.model.eq("unadj")]
        if len(st):
            b = st.loc[st.padj_full.idxmin()]
            row.update({
                "stage7_track": b.track, "stage7_best_method": b.method,
                "stage6_k_cohorts": int(b.k_full),
                "stage6_fe_log2FC": float(b.fe_log2FC_full),
                "stage6_padj": float(b.padj_full),
                "stage7_loo_significant": f"{int(b.n_loo_significant)}/{int(b.n_loo_analyses)}",
                "stage7_stability_class": b.stability_class,
            })
        else:
            row.update({"stage7_track": "", "stage7_best_method": "",
                        "stage6_k_cohorts": pd.NA, "stage6_fe_log2FC": pd.NA,
                        "stage6_padj": pd.NA, "stage7_loo_significant": "",
                        "stage7_stability_class": "not evaluated"})

        # External cross-references held by HGNC (identifiers, not evidence).
        for col, out_col in (("lncipedia", "xref_lncipedia"),
                             ("lncrnadb", "xref_lncrnadb"),
                             ("rna_central_id", "xref_rnacentral"),
                             ("ensembl_gene_id", "xref_ensembl")):
            row[out_col] = hgnc[col].get(cand, "") if col in hgnc.columns else ""

        # Evidence columns: filled from the external-evidence pass if it ran,
        # otherwise explicitly marked as not retrieved - never left blank.
        if ext is not None and cand in ext.index:
            e = ext.loc[cand]
            e = e.iloc[0] if isinstance(e, pd.DataFrame) else e
            row["tissue_expression_evidence"] = e.get("tissue_expression_evidence", "")
            row["existing_functional_evidence"] = e.get("functional_evidence", "")
            row["published_diabetes_or_blood_association"] = e.get(
                "diabetes_or_blood_association", "")
            row["external_evidence_sources"] = e.get("sources", "")
        else:
            na = "not retrieved (see docs/stage8_enrichment_report.md §10)"
            row["tissue_expression_evidence"] = na
            row["existing_functional_evidence"] = na
            row["published_diabetes_or_blood_association"] = na
            row["external_evidence_sources"] = ""

        rows.append(row)

    df = pd.DataFrame(rows)
    df["annotation_confidence"] = [_confidence(r) for _, r in df.iterrows()]
    df["limitations"] = [_limitations(r) for _, r in df.iterrows()]
    return df


def _confidence(r: pd.Series) -> str:
    """A stated, rule-based confidence label - not a score to be ranked on."""
    if r.n_gencode_records == 0:
        return "none — no GENCODE v44 record"
    bits = []
    levels = str(r.gencode_level).split(";")
    if "1" in levels:
        bits.append("GENCODE level 1 (validated)")
    elif "2" in levels:
        bits.append("GENCODE level 2 (manually annotated)")
    else:
        bits.append(f"GENCODE level {r.gencode_level}")
    if r.biotype_ambiguous_stage3:
        bits.append("biotype AMBIGUOUS across records")
    if int(r.n_gencode_records) > 1:
        bits.append(f"{int(r.n_gencode_records)} overlapping gene records")
    if int(r.measured_n_whole_blood_cohorts or 0) == 0:
        bits.append("not measured in any whole-blood cohort here")
    return "; ".join(bits)


def _limitations(r: pd.Series) -> str:
    out = ["proximity to a protein-coding gene is a coordinate fact, not "
           "evidence of regulation"]
    if "intragenic_same_strand" in str(r.relationship):
        out.append("intronic vs other same-strand containment not resolved "
                   "(no exon-level analysis)")
    if r.biotype_ambiguous_stage3:
        out.append("expression here is the sum over overlapping features of "
                   "conflicting biotype (Stage 3 §A.3)")
    if int(r.measured_n_whole_blood_cohorts or 0) == 0:
        out.append("no whole-blood measurement in this project, so no "
                   "cross-cohort claim is possible")
    elif int(r.measured_n_whole_blood_cohorts or 0) < 6:
        out.append(f"measured in only {int(r.measured_n_whole_blood_cohorts)} of 7 "
                   "whole-blood cohorts; directional-replication rules are "
                   "structurally underpowered below 6 (Stage 7 §3)")
    if str(r.stage7_stability_class) not in ("moderately stable",):
        out.append(f"leave-one-cohort-out class: {r.stage7_stability_class}")
    out.append("not a biomarker; no independent experimental validation exists "
               "in this project")
    return "; ".join(out)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    # The per-candidate rollup of table 11, built by
    # build_external_evidence_table.py. Every value in it traces to a retrieved
    # record; candidates with nothing retrieved get an explicit "none retrieved".
    ext_path = OUT / "external_evidence_rollup.csv"
    external = pd.read_csv(ext_path) if ext_path.exists() else None
    df = build_table(external)
    df.to_csv(OUT / "table_09_lncrna_annotation.csv", index=False)
    cols = ["candidate", "gene_biotype", "sub_biotype", "locus", "strand",
            "nearest_protein_coding_gene", "distance_bp", "relationship",
            "measured_n_whole_blood_cohorts", "stage7_stability_class"]
    print(df[cols].to_string(index=False))
    print(f"\nwrote -> {OUT}/table_09_lncrna_annotation.csv "
          f"({len(df)} candidates, {len(df.columns)} columns)")
    if external is None:
        print("NOTE: external evidence not yet retrieved; evidence columns are "
              "marked 'not retrieved'. Run external_evidence.py, then re-run.")


if __name__ == "__main__":
    main()
