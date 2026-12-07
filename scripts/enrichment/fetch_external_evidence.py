#!/usr/bin/env python3
"""
fetch_external_evidence.py — retrieve the external evidence Stage 8 cites.

WHAT THIS DOES AND WHY IT IS SEPARATE. It performs every network request Stage 8
needs and caches the raw responses to disk. Nothing downstream touches the
network, so the enrichment and annotation steps stay reproducible offline, and
the retrieved text is auditable rather than remembered.

**No reference is ever written down that was not retrieved here.** The curated
evidence table (table_11) is keyed on the identifiers this script returns; a
claim with no cached record behind it cannot enter it.

RUNNING IT ON THIS MACHINE. WSL has no working DNS here (docs/stage8_design.md
§0.5), so this script is run with the Windows interpreter while every other
Stage 8 script runs in the WSL venv:

    C:\\Python314\\python.exe scripts\\enrichment\\fetch_external_evidence.py

Sources, all public and unauthenticated:
  * Europe PMC REST  - literature (the Stage 7 precedent for this project)
  * GTEx API v2      - tissue expression, including whole blood specifically
  * UniProt REST     - protein-level function, for the coding candidates

If a source is unreachable, the failure is recorded in the cache manifest and
reported. It is never silently replaced by another source.
"""
from __future__ import annotations

import json
import sys
import time
from datetime import date, timezone, datetime
from pathlib import Path

import requests

OUT = Path("results/revised/stage8")
CACHE = OUT / "external_evidence_cache"

EUROPEPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
GTEX_GENE = "https://gtexportal.org/api/v2/reference/gene"
GTEX_MEDIAN = "https://gtexportal.org/api/v2/expression/medianGeneExpression"
UNIPROT = "https://rest.uniprot.org/uniprotkb/search"
#: Required explicitly: without it medianGeneExpression returns 200 + 0 rows.
GTEX_DATASET = "gtex_v8"

#: The lncRNA / non-coding candidates from docs/stage8_design.md §5.
LNCRNA_CANDIDATES = ["BAIAP2-DT", "GABPB1-AS1", "LINC00963", "TAPT1-AS1",
                     "SNHG19", "LINC02044", "ENSG00000261799", "SIGLEC17P",
                     "ZBED3"]

#: The original manuscript's protein-coding candidates (after harmonisation:
#: H2AFY -> MACROH2A1). Needed so that every candidate in table 10 gets a
#: real literature-retrieval result instead of a blank.
ORIGINAL_CODING = ["EPHA2", "TPCN1", "LAS1L", "TM9SF4", "MACROH2A1"]

#: The genes carrying S1's only multi-gene, multi-family enrichment signal
#: (the neutrophil/secretory-granule cluster), so its biology can be checked
#: against the literature rather than asserted.
GRANULE_GENES = ["CAMP", "CHIT1", "CRISP3", "MMP8", "RETN", "CD93", "DIAPH1",
                 "SRP14", "STING1"]

#: Disease/tissue context terms. Kept broad on purpose: a narrow query that
#: returns nothing would understate the evidence, and every hit is read before
#: it is used.
CONTEXT = ('(diabetes OR "insulin resistance" OR glycaemia OR glycemia OR '
           '"blood glucose" OR HbA1c OR "whole blood" OR leukocyte OR '
           'neutrophil OR monocyte)')

#: Europe PMC rejects "CITED_BY desc" with HTTP 503; the field is "CITED".
#: Verified directly against the live API before being used here.
#: Specific records cited in the Stage 8 interpretation, fetched by identifier
#: so that nothing is cited from recollection. PMID 33261667 is the IMI-DIRECT
#: whole-blood study behind Stage 7's PC-B neutrophil-granule positive control,
#: which the Stage 8 primary finding converges with.
EXTRA_PMIDS = ["33261667"]

SORT = "CITED desc"
PAGE_SIZE = 25
SLEEP = 0.34  # courteous rate limit for unauthenticated public APIs


def _get(session: requests.Session, url: str, params: dict, label: str,
         manifest: list[dict]) -> dict | None:
    """One GET, cached to disk, with the outcome recorded either way."""
    path = CACHE / f"{label}.json"
    try:
        r = session.get(url, params=params, timeout=60)
        r.raise_for_status()
        payload = r.json()
        path.write_text(json.dumps(payload, indent=1), encoding="utf-8")
        manifest.append({"label": label, "url": r.url, "status": r.status_code,
                         "ok": True, "bytes": len(r.content), "error": ""})
        return payload
    except Exception as exc:                                  # noqa: BLE001
        manifest.append({"label": label, "url": url, "status": "",
                         "ok": False, "bytes": 0, "error": f"{type(exc).__name__}: {exc}"})
        print(f"  FAILED {label}: {exc}", file=sys.stderr)
        return None
    finally:
        time.sleep(SLEEP)


def europepmc(session, gene: str, manifest: list[dict], kind: str) -> list[dict]:
    """Literature records for one gene, with abstracts (resultType=core).

    THREE QUERY KINDS, and the distinction matters. A default Europe PMC query
    searches full text, so a gene named only in a supplementary table scores a
    hit: `"ZBED3"` returns 50 records of which **zero** name ZBED3 in the title
    or abstract, because the large T2D GWAS papers carry it in their supplements.
    Citing those as "ZBED3 evidence" from a hit count alone would be exactly the
    fabrication docs/stage8_design.md §7 forbids.

      general    full-text match; retained only to document that gap
      context    full-text match, restricted to diabetes/blood terms
      title_abs  TITLE_ABS-scoped - the gene is genuinely discussed. **This is
                 the only kind used for curated evidence claims.**
    """
    if kind == "title_abs":
        query = f'TITLE_ABS:"{gene}"'
    elif kind == "context":
        query = f'"{gene}" AND {CONTEXT}'
    else:
        query = f'"{gene}"'
    label = f"europepmc_{gene}_{kind}"
    payload = _get(session, EUROPEPMC,
                   {"query": query, "format": "json", "resultType": "core",
                    "pageSize": PAGE_SIZE, "sort": SORT},
                   label, manifest)
    if not payload:
        return []
    rows = []
    for r in payload.get("resultList", {}).get("result", []):
        rows.append({
            "gene": gene,
            "query_kind": kind,
            "source": "Europe PMC",
            "identifier": f"PMID:{r.get('pmid')}" if r.get("pmid") else
                          (f"DOI:{r.get('doi')}" if r.get("doi") else r.get("id", "")),
            "pmid": r.get("pmid", ""), "doi": r.get("doi", ""),
            "title": (r.get("title") or "").strip(),
            "journal": (r.get("journalInfo", {}) or {}).get("journal", {}).get("title", ""),
            "year": r.get("pubYear", ""),
            "cited_by": r.get("citedByCount", 0),
            "is_open_access": r.get("isOpenAccess", "N"),
            "pub_types": ";".join(r.get("pubTypeList", {}).get("pubType", []) or []),
            "abstract": (r.get("abstractText") or "").replace("\n", " ").strip(),
        })
    return rows


def europepmc_by_pmid(session, pmid: str, manifest: list[dict]) -> list[dict]:
    """One record fetched by identifier, for a paper cited by name."""
    payload = _get(session, EUROPEPMC,
                   {"query": f"EXT_ID:{pmid} AND SRC:MED", "format": "json",
                    "resultType": "core", "pageSize": 1},
                   f"europepmc_pmid_{pmid}", manifest)
    rows = []
    for r in (payload or {}).get("resultList", {}).get("result", []):
        rows.append({
            "gene": "(cited directly)", "query_kind": "by_pmid",
            "source": "Europe PMC",
            "identifier": f"PMID:{r.get('pmid')}",
            "pmid": r.get("pmid", ""), "doi": r.get("doi", ""),
            "title": (r.get("title") or "").strip(),
            "journal": (r.get("journalInfo", {}) or {}).get("journal", {}).get("title", ""),
            "year": r.get("pubYear", ""), "cited_by": r.get("citedByCount", 0),
            "is_open_access": r.get("isOpenAccess", "N"),
            "pub_types": ";".join(r.get("pubTypeList", {}).get("pubType", []) or []),
            "abstract": (r.get("abstractText") or "").replace(chr(10), " ").strip(),
        })
    return rows


def gtex(session, gene: str, manifest: list[dict],
         legacy_symbols: dict[str, list[str]] | None = None) -> dict:
    """Whole-blood median TPM for one gene, via GTEx's own gencode id.

    TWO TRAPS IN THIS API, both verified directly and both silent:

    1. `medianGeneExpression` returns **HTTP 200 with zero rows** unless
       `datasetId` is given explicitly. Taken at face value that reads as "not
       expressed in any tissue", which is the opposite of what it means. CAMP
       returns 0 tissues without `datasetId=gtex_v8` and 54 with it.
    2. GTEx keys everything on **its own GENCODE v26**, which predates several
       current HGNC symbols - `STING1` (was TMEM173) and `BAIAP2-DT` have no
       v26 record under their current names. So a symbol miss is retried
       against HGNC previous symbols rather than reported as absent: the same
       identifier-vintage problem Stage 3 documented for the cohorts
       themselves.
    """
    tried = [gene] + list((legacy_symbols or {}).get(gene, []))
    rec, used = [], gene
    for i, candidate in enumerate(tried):
        g = _get(session, GTEX_GENE, {"geneId": candidate},
                 f"gtex_gene_{gene}" + (f"_alt{i}" if i else ""), manifest)
        rec = (g or {}).get("data") or []
        if rec:
            used = candidate
            break
    if not rec:
        return {"gene": gene, "gtex_symbol_used": "", "gtex_gencode_id": "",
                "gtex_gene_type": "", "gtex_whole_blood_median_tpm": None,
                "gtex_n_tissues_reported": 0,
                "gtex_note": "no GTEx (GENCODE v26) gene record under this "
                             f"symbol or its HGNC previous symbols: {tried}"}
    gencode_id = rec[0].get("gencodeId", "")
    gene_type = rec[0].get("geneType", "")
    allt = _get(session, GTEX_MEDIAN,
                {"gencodeId": gencode_id, "datasetId": GTEX_DATASET},
                f"gtex_median_{gene}", manifest)
    data = (allt or {}).get("data") or []
    wb = next((d for d in data
               if d.get("tissueSiteDetailId") == "Whole_Blood"), None)
    return {"gene": gene, "gtex_symbol_used": used, "gtex_gencode_id": gencode_id,
            "gtex_gene_type": gene_type,
            "gtex_whole_blood_median_tpm": (wb or {}).get("median"),
            "gtex_n_tissues_reported": len(data),
            "gtex_note": ("" if wb else
                          "no Whole_Blood row returned" if data else
                          "no expression data returned for this gencode id")}


def hgnc_legacy_symbols(path: Path = Path("data/reference/hgnc_complete_set.txt"),
                        ) -> dict[str, list[str]]:
    """current symbol -> its HGNC previous symbols, for the GTEx v26 retry."""
    import pandas as pd
    h = pd.read_csv(path, sep="\t", dtype=str, low_memory=False)
    h = h[h.status.eq("Approved")]
    out: dict[str, list[str]] = {}
    for sym, prev in zip(h.symbol, h.prev_symbol):
        if isinstance(prev, str) and prev.strip():
            out[sym] = [p.strip() for p in prev.split("|") if p.strip()]
    return out


def uniprot(session, gene: str, manifest: list[dict]) -> dict:
    """Reviewed human UniProt function annotation, for coding candidates."""
    payload = _get(session, UNIPROT,
                   {"query": f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true",
                    "size": 1, "format": "json",
                    "fields": "accession,protein_name,cc_function"},
                   f"uniprot_{gene}", manifest)
    res = (payload or {}).get("results") or []
    if not res:
        return {"gene": gene, "uniprot_accession": "", "uniprot_function": "",
                "uniprot_note": "no reviewed human entry"}
    r = res[0]
    func = ""
    for c in r.get("comments", []) or []:
        if c.get("commentType") == "FUNCTION":
            texts = [t.get("value", "") for t in c.get("texts", []) or []]
            func = " ".join(t for t in texts if t)
            break
    return {"gene": gene, "uniprot_accession": r.get("primaryAccession", ""),
            "uniprot_function": func.replace("\n", " ").strip(),
            "uniprot_note": ""}


def main() -> None:
    CACHE.mkdir(parents=True, exist_ok=True)
    manifest: list[dict] = []
    session = requests.Session()
    session.headers["User-Agent"] = ("t2d-blood-lncrna Stage 8 "
                                     "(academic research; contact via repository)")

    genes = LNCRNA_CANDIDATES + ORIGINAL_CODING + GRANULE_GENES
    print(f"retrieving external evidence for {len(genes)} genes "
          f"({len(LNCRNA_CANDIDATES)} non-coding candidates, "
          f"{len(GRANULE_GENES)} granule-cluster genes)")

    lit: list[dict] = []
    for g in genes:
        print(f"  Europe PMC  {g}", flush=True)
        for kind in ("title_abs", "context", "general"):
            lit += europepmc(session, g, manifest, kind)

    for pmid in EXTRA_PMIDS:
        print(f"  Europe PMC  PMID:{pmid}", flush=True)
        lit += europepmc_by_pmid(session, pmid, manifest)

    legacy = hgnc_legacy_symbols()
    expr = [gtex(session, g, manifest, legacy) for g in
            [*LNCRNA_CANDIDATES, *ORIGINAL_CODING, *GRANULE_GENES]]
    prot = [uniprot(session, g, manifest)
            for g in GRANULE_GENES + ["ZBED3"] + ORIGINAL_CODING]

    import pandas as pd
    stamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
    for rows in (lit, expr, prot):
        for r in rows:
            r["access_datetime_utc"] = stamp

    pd.DataFrame(lit).to_csv(OUT / "external_literature_records.csv", index=False)
    pd.DataFrame(expr).to_csv(OUT / "external_gtex_expression.csv", index=False)
    pd.DataFrame(prot).to_csv(OUT / "external_uniprot_function.csv", index=False)
    mf = pd.DataFrame(manifest)
    mf.insert(0, "access_date", date.today().isoformat())
    mf.to_csv(OUT / "external_evidence_fetch_manifest.csv", index=False)

    n_fail = int((~mf.ok).sum())
    print(f"\nliterature records: {len(lit)}  "
          f"(distinct genes with >=1 hit: "
          f"{pd.DataFrame(lit).gene.nunique() if lit else 0})")
    print(f"GTEx rows: {len(expr)}   UniProt rows: {len(prot)}")
    print(f"requests: {len(mf)}  failed: {n_fail}")
    if n_fail:
        print("FAILED REQUESTS (reported, not substituted):")
        print(mf[~mf.ok][["label", "error"]].to_string(index=False))
    print(f"cache -> {CACHE}")


if __name__ == "__main__":
    main()
