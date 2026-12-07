#!/usr/bin/env python3
"""
fetch_tf_evidence.py — Phase E evidence retrieval for candidate transcription factors.

THE DISTINCTION THIS EXISTS TO ENFORCE. A motif in a promoter is a string match.
Phase E asks six separate questions about each transcription factor, and they
must not be collapsed into one:

  1. is the motif enriched at sequence level?        (Phase D, not here)
  2. is the factor expressed in whole blood?         (GTEx, here)
  3. does it bind in blood cells?                    (literature, here)
  4. does it regulate the implicated genes?          (literature, here)
  5. is it linked to T2D at all?                     (literature, here)
  6. is there whole-blood T2D-specific evidence?     (literature, here)

Question 2 is answerable from a database. Questions 3-6 are answerable only from
papers, which are retrieved here and read before anything is claimed. The
curated reading lives in `build_tf_evidence_table.py`, which fails if it cites a
PMID this script never retrieved.

Europe PMC queries are TITLE_ABS-scoped. Stage 8 established why: a default
full-text query returns records that merely list a gene in a supplementary
table, which would let a hit count masquerade as evidence.

Run with the Windows interpreter (WSL has no DNS here, deviation B28):
    C:\\Python314\\python.exe scripts\\motif\\fetch_tf_evidence.py
"""
from __future__ import annotations

import json
import sys
import time
from datetime import date, datetime, timezone
from pathlib import Path

import requests

OUT = Path("results/revised/stage9")
CACHE = OUT / "tf_evidence_cache"

EUROPEPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
GTEX_GENE = "https://gtexportal.org/api/v2/reference/gene"
GTEX_MEDIAN = "https://gtexportal.org/api/v2/expression/medianGeneExpression"
GTEX_DATASET = "gtex_v8"

#: The transcription factors the manuscript names in 3.4 and the Discussion.
MANUSCRIPT_TFS = ["NR1H4", "PPARA", "VDR", "HIF1A"]

#: Query axes: the context clause only. Each query is built as
#: `TITLE_ABS:"<TF>" AND (<context>)`, so the factor itself must appear in the
#: title or abstract and the axes stay separable in the evidence table.
AXES = {
    "blood_expression": '("whole blood" OR leukocyte OR neutrophil OR monocyte '
                        'OR lymphocyte) AND (expression OR expressed)',
    "blood_binding": '("ChIP-seq" OR "ChIP-chip" OR "chromatin immunoprecipitation" '
                     'OR "ATAC-seq") AND ("whole blood" OR leukocyte OR neutrophil '
                     'OR monocyte OR macrophage)',
    "t2d_link": '"type 2 diabetes" OR "insulin resistance" OR "glucose homeostasis"',
    "t2d_blood": '"type 2 diabetes" AND ("whole blood" OR leukocyte OR neutrophil '
                 'OR monocyte)',
}
SORT = "CITED desc"
PAGE_SIZE = 20
SLEEP = 0.34


def _get(session, url, params, label, manifest):
    path = CACHE / f"{label}.json"
    try:
        r = session.get(url, params=params, timeout=90)
        r.raise_for_status()
        payload = r.json()
        path.write_text(json.dumps(payload, indent=1), encoding="utf-8")
        manifest.append({"label": label, "url": r.url, "status": r.status_code,
                         "ok": True, "error": ""})
        return payload
    except Exception as exc:                                   # noqa: BLE001
        manifest.append({"label": label, "url": url, "status": "", "ok": False,
                         "error": f"{type(exc).__name__}: {exc}"})
        print(f"  FAILED {label}: {type(exc).__name__}", file=sys.stderr)
        return None
    finally:
        time.sleep(SLEEP)


def literature(session, tf, axis, context, manifest):
    query = f'TITLE_ABS:"{tf}" AND ({context})'
    payload = _get(session, EUROPEPMC,
                   {"query": query, "format": "json", "resultType": "core",
                    "pageSize": PAGE_SIZE, "sort": SORT},
                   f"epmc_{tf}_{axis}", manifest)
    rows = []
    for r in (payload or {}).get("resultList", {}).get("result", []):
        rows.append({
            "tf": tf, "axis": axis, "source": "Europe PMC",
            "pmid": r.get("pmid", ""), "doi": r.get("doi", ""),
            "title": (r.get("title") or "").strip(),
            "journal": (r.get("journalInfo", {}) or {}).get("journal", {}).get("title", ""),
            "year": r.get("pubYear", ""), "cited_by": r.get("citedByCount", 0),
            "abstract": (r.get("abstractText") or "").replace(chr(10), " ").strip(),
            "query": query,
        })
    return rows


def gtex_whole_blood(session, tf, manifest):
    g = _get(session, GTEX_GENE, {"geneId": tf}, f"gtex_gene_{tf}", manifest)
    rec = (g or {}).get("data") or []
    if not rec:
        return {"tf": tf, "gtex_gencode_id": "", "gtex_whole_blood_median_tpm": None,
                "gtex_note": "no GTEx (GENCODE v26) record under this symbol"}
    gid = rec[0].get("gencodeId", "")
    allt = _get(session, GTEX_MEDIAN, {"gencodeId": gid, "datasetId": GTEX_DATASET},
                f"gtex_median_{tf}", manifest)
    data = (allt or {}).get("data") or []
    wb = next((d for d in data if d.get("tissueSiteDetailId") == "Whole_Blood"), None)
    ranked = sorted(data, key=lambda d: -(d.get("median") or 0))
    rank = next((i + 1 for i, d in enumerate(ranked)
                 if d.get("tissueSiteDetailId") == "Whole_Blood"), None)
    return {"tf": tf, "gtex_gencode_id": gid,
            "gtex_whole_blood_median_tpm": (wb or {}).get("median"),
            "gtex_n_tissues": len(data),
            "gtex_whole_blood_rank_of_tissues": rank,
            "gtex_note": "" if wb else "no Whole_Blood row returned"}


def main() -> None:
    CACHE.mkdir(parents=True, exist_ok=True)
    extra = sys.argv[1:]
    tfs = list(dict.fromkeys(MANUSCRIPT_TFS + extra))
    print(f"retrieving evidence for {len(tfs)} transcription factors: {tfs}")

    session = requests.Session()
    session.headers["User-Agent"] = ("t2d-blood-lncrna Stage 9 "
                                     "(academic research; contact via repository)")
    manifest, lit, expr = [], [], []
    for tf in tfs:
        print(f"  {tf}", flush=True)
        for axis, template in AXES.items():
            lit += literature(session, tf, axis, template, manifest)
        expr.append(gtex_whole_blood(session, tf, manifest))

    import pandas as pd
    stamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
    for rows in (lit, expr):
        for r in rows:
            r["access_datetime_utc"] = stamp

    pd.DataFrame(lit).to_csv(OUT / "tf_literature_records.csv", index=False)
    pd.DataFrame(expr).to_csv(OUT / "tf_gtex_expression.csv", index=False)
    mf = pd.DataFrame(manifest)
    mf.insert(0, "access_date", date.today().isoformat())
    mf.to_csv(OUT / "tf_evidence_fetch_manifest.csv", index=False)

    n_fail = int((~mf.ok).sum())
    print(f"\nliterature records: {len(lit)}; GTEx rows: {len(expr)}")
    print(f"requests {len(mf)}, failed {n_fail}")
    if n_fail:
        print(mf[~mf.ok][["label", "error"]].to_string(index=False))
    if len(lit):
        print("\nrecords per TF per axis:")
        print(pd.DataFrame(lit).groupby(["tf", "axis"]).size()
              .unstack(fill_value=0).to_string())


if __name__ == "__main__":
    main()
