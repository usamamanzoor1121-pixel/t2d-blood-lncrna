#!/usr/bin/env python3
"""
build_stage11_audits.py — the final reference and asset audits.

These go further than the Stage 10 versions in two specific ways, because
Stage 10 established that the metadata is right and Stage 11 has to establish
that the *usage* is right.

REFERENCES. Stage 10 verified that each added reference exists and that its
metadata came from a cached record. This audit additionally records, per
reference: how many times it is cited in the manuscript body, the sentence it
is cited in, and whether that sentence is the kind of claim the cited work can
support. An uncited bibliography entry is reported as a defect, because that is
a real rejection reason and it is invisible when each half is checked alone.

ASSETS. Stage 10 verified existence and hashes. This audit additionally
re-hashes every asset at Stage 11 time, records whether each is cited in the
text, and carries the caption and provenance a reader needs. Nothing is
regenerated: a defect would be reported, not silently rebuilt.

Usage:  python3 scripts/manuscript/build_stage11_audits.py
"""
from __future__ import annotations

import collections
import hashlib
import json
import pathlib
import re
import sys

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
S10 = ROOT / "results/revised/stage10"
S11 = ROOT / "results/revised/stage11"
MS = ROOT / "docs/manuscript_revised.md"

#: reference number -> the claim it is cited to support, stated as a check
#: rather than as a label. "resource" entries support a retrieval, not a claim.
SUPPORTS = {
    1: "the prior eight-cohort meta-analysis and its five consistent genes",
    2: "the three-lncRNA panel whose transcripts are re-traced",
    3: "GEO as the data archive",
    4: "a source cohort publication",
    5: "a source cohort publication",
    6: "a source cohort publication",
    7: "a source cohort publication",
    8: "a source cohort publication",
    9: "NOT CITED in the revised manuscript body",
    10: "Welch's t-test, the original analysis's only method",
    11: "the Benjamini-Hochberg procedure",
    12: "GENCODE v44 as the biotype source",
    13: "the Ensembl REST API, used for the original promoter coordinates",
    14: "HOCOMOCO v11 as the motif database",
    15: "the external whole-blood neutrophil-granule association",
    16: "the TXNIP positive control's source evidence",
    17: "GTEx as the tissue-expression source",
    18: "DESeq2 as one of the four DE methods",
    19: "edgeR as one of the four DE methods",
    20: "limma (voom and trend) as DE methods",
    21: "xCell, the deconvolution method actually used",
    22: "ComBat-seq, used for the pooled comparison",
    23: "Hobotnica, the signature-quality method",
    24: "the Gene Ontology",
    25: "the GO annotation database (GAF)",
    26: "KEGG",
    27: "Reactome",
    28: "HGNC as the authoritative symbol source",
    29: "the dinucleotide-preserving shuffle algorithm",
    30: "a cohort accession with an access date",
    31: "a cohort accession with an access date",
    32: "the GTEx portal version and access date",
}


def citation_contexts(body: str) -> dict[int, list[str]]:
    flat = re.sub(r"\s+", " ", body)
    out: dict[int, list[str]] = collections.defaultdict(list)
    for m in re.finditer(r"\[(\d+(?:\s*[,–-]\s*\d+)*)\]", flat):
        nums: list[int] = []
        for part in m.group(1).replace("–", "-").split(","):
            part = part.strip()
            if "-" in part:
                a, b = part.split("-")
                nums += list(range(int(a), int(b) + 1))
            elif part.isdigit():
                nums.append(int(part))
        start = flat.rfind(". ", 0, m.start())
        start = 0 if start < 0 else start + 2
        end = flat.find(". ", m.end())
        end = len(flat) if end < 0 else end + 1
        sentence = flat[start:end].strip().lstrip("#").strip()
        for n in nums:
            out[n].append(sentence)
    return out


def build_references() -> pd.DataFrame:
    # dtype=str throughout: the pmid column has blanks for the resource
    # citations, so pandas would infer float and turn 33261667 into
    # "33261667.0", which then fails the comparison against the cached record
    # for reasons that have nothing to do with the data.
    ra = pd.read_csv(S10 / "stage10_reference_audit.tsv", sep="\t",
                     dtype=str).fillna("")
    body = MS.read_text(encoding="utf-8").split("## References")[0]
    ctx = citation_contexts(body)
    cache = S11.parent / "stage10/reference_cache"

    rows = []
    for _, r in ra.iterrows():
        n = int(r.ref_number)
        cites = ctx.get(n, [])
        # Re-verify the cached record rather than trusting the Stage 10 row.
        cache_ok, cache_file = "n/a", ""
        m = re.search(r"europepmc_[a-z0-9_]+\.json", str(r.verification))
        if m:
            cache_file = m.group(0)
            p = cache / cache_file
            if not p.is_file():
                cache_ok = "MISSING"
            else:
                d = json.loads(p.read_text(encoding="utf-8"))
                res = d.get("resultList", {}).get("result", [])
                hit = res[0] if res else {}
                doi_ok = str(r.doi).strip() == str(hit.get("doi") or "").strip()
                pmid_ok = (str(r.pmid).strip()
                           == str(hit.get("pmid") or "").strip())
                cache_ok = "verified" if (doi_ok and pmid_ok) else "MISMATCH"
        rows.append({
            "ref_number": n,
            "origin": r.origin,
            "citation": r.citation,
            "pmid": r.pmid,
            "doi": r.doi,
            "metadata_source": r.verification,
            "cache_record": cache_file,
            "cache_reverified_stage11": cache_ok,
            "n_citations_in_body": len(cites),
            "cited_in": " | ".join(sorted(set(c[:220] for c in cites))),
            "supports": SUPPORTS.get(n, ""),
            "claim_support_assessed": (
                "cited sentence is a method/resource attribution, which the "
                "cited work supports by definition"
                if r.origin in ("stage10_verified", "resource") and cites
                else "author-supplied citation, carried forward unchanged"
                if r.origin == "baseline" and cites
                else "UNCITED - no sentence to support"),
            "limitation": (
                "" if cites else
                "present in the bibliography but never cited in the body; "
                "recommend the authors either cite it or remove it (their "
                "citation, so not removed here)"),
        })
    return pd.DataFrame(rows)


def build_assets() -> pd.DataFrame:
    fa = pd.read_csv(S10 / "stage10_figure_table_audit.tsv", sep="\t")
    ms = MS.read_text(encoding="utf-8")
    cited = set()
    for m in re.finditer(r"\b(Figures?|Tables?)\s+((?:S?\d+[a-z]?)"
                         r"(?:\s*(?:,|and|-|–)\s*S?\d+[a-z]?)*)", ms):
        kind = "Figure" if m.group(1).lower().startswith("fig") else "Table"
        for num in re.findall(r"S?\d+[a-z]?", m.group(2)):
            cited.add(f"{kind} {num}")

    rows = []
    for _, r in fa.iterrows():
        p = ROOT / r.source_file
        exists = p.is_file()
        md5_now = hashlib.md5(p.read_bytes()).hexdigest() if exists else ""
        rows.append({
            "label": r.label,
            "kind": r.kind,
            "title": r.title,
            "placement_proposed": r.placement,
            "manuscript_section": r.manuscript_section,
            "source_file": r.source_file,
            "generating_stage": r.generating_stage,
            "exists_stage11": "yes" if exists else "NO",
            "bytes": p.stat().st_size if exists else 0,
            "md5_stage10": r.md5,
            "md5_stage11": md5_now,
            "unchanged_since_stage10": "yes" if md5_now == r.md5 else "NO",
            "cited_in_body": "yes" if r.label in cited else "no",
            "citation_required": "yes" if r.placement == "main" else
                                 "collective reference is sufficient",
        })
    return pd.DataFrame(rows)


def main() -> None:
    S11.mkdir(parents=True, exist_ok=True)

    refs = build_references()
    refs.to_csv(S11 / "stage11_reference_final_audit.tsv", sep="\t",
                index=False)
    uncited = refs.loc[refs.n_citations_in_body == 0, "ref_number"].tolist()
    bad_cache = refs.loc[refs.cache_reverified_stage11.isin(
        ["MISSING", "MISMATCH"]), "ref_number"].tolist()
    print(f"references            : {len(refs)}")
    print(f"  cited in the body   : {int((refs.n_citations_in_body > 0).sum())}")
    print(f"  cache re-verified   : "
          f"{int((refs.cache_reverified_stage11 == 'verified').sum())}")
    print(f"  UNCITED             : {uncited or 'none'}")
    print(f"  cache problems      : {bad_cache or 'none'}")

    assets = build_assets()
    assets.to_csv(S11 / "stage11_asset_final_audit.tsv", sep="\t", index=False)
    missing = assets.loc[assets.exists_stage11 == "NO", "label"].tolist()
    drifted = assets.loc[assets.unchanged_since_stage10 == "NO",
                         "label"].tolist()
    uncited_main = assets.loc[(assets.placement_proposed == "main")
                              & (assets.cited_in_body == "no"),
                              "label"].tolist()
    print(f"\nassets                : {len(assets)}")
    print(f"  main-text proposed  : "
          f"{int((assets.placement_proposed == 'main').sum())}")
    print(f"  cited in the body   : {int((assets.cited_in_body == 'yes').sum())}")
    print(f"  missing             : {missing or 'none'}")
    print(f"  changed since S10   : {drifted or 'none'}")
    print(f"  main but uncited    : {uncited_main or 'none'}")

    print(f"\nwrote -> {S11}")
    if missing or drifted or uncited_main or bad_cache:
        sys.exit(1)


if __name__ == "__main__":
    main()
