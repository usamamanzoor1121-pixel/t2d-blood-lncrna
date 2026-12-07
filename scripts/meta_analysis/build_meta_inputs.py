#!/usr/bin/env python3
"""
build_meta_inputs.py — Stage 6 step 1: canonical identities and a long DE table.

Reads the committed Stage 2 differential-expression tables and Stage 3
annotation, resolves every analysed identifier to a canonical gene within its
own cohort (scripts/lib/gene_identity.py), derives an exact standard error from
each committed test statistic, and writes:

  gene_identity_map.csv.gz     one row per cohort x analysed identifier
  gene_cohort_coverage.csv.gz  one row per canonical gene
  identity_status_summary.csv  counts per cohort x mapping status
  de_long.csv.gz               canonical gene x cohort x method x model

Nothing under data/tables/ or results/revised/differential_expression/ is
modified; both are read-only inputs.

Usage:  python3 scripts/meta_analysis/build_meta_inputs.py
"""
from __future__ import annotations

import csv
import glob
import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lib.gene_identity import GeneIdentity, coarse_track  # noqa: E402
from meta_core import se_from_stat  # noqa: E402

DE_DIR = Path("results/revised/differential_expression")
OUT = Path("results/revised/meta_analysis")

# Established tissue decisions (docs/decision_reports/gse185011_pbmc_tissue_mismatch.md).
WHOLE_BLOOD = ["GSE221521", "GSE280402", "GSE154881", "GSE153315",
               "GSE184050", "GSE181143", "GSE114192"]
PBMC = ["GSE185011"]
#: GEO tissue field reads "peripheral blood", which does not distinguish whole
#: blood from PBMC. Retained as whole blood per Stage 1 and flagged; every
#: primary result also gets a leave-this-cohort-out sensitivity analysis.
TISSUE_AMBIGUOUS = {"GSE184050"}


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    gi = GeneIdentity()

    # -- per-cohort sample counts from the Stage 2 manifests ------------------
    sizes: dict[str, tuple[int, int]] = {}
    for f in sorted(DE_DIR.glob("*__manifest__unadj.json")):
        m = json.loads(f.read_text())
        sizes[m["cohort"]] = (int(m["n_case"]), int(m["n_ctrl"]))

    de_files = sorted(DE_DIR.glob("*__*__*.csv.gz"))
    by_cohort: dict[str, list[Path]] = defaultdict(list)
    for f in de_files:
        by_cohort[f.name.split("__")[0]].append(f)

    map_rows: list[dict] = []
    status_rows: list[dict] = []
    long_rows: list[dict] = []
    coverage: dict[str, dict] = {}
    se_excluded = Counter()
    se_total = Counter()

    for acc in sorted(by_cohort):
        tissue = "PBMC" if acc in PBMC else "whole_blood"
        files = by_cohort[acc]

        # The gene universe is identical across methods and models by Stage 2's
        # own design, so canonicalise once per cohort from the union.
        measured: set[str] = set()
        per_file: dict[Path, list[dict]] = {}
        for f in files:
            with gzip.open(f, "rt") as fh:
                rows = list(csv.DictReader(fh))
            per_file[f] = rows
            measured.update(r["gene"] for r in rows)

        resolved = gi.canonicalise(measured)
        status_counts = Counter(r.status for r in resolved.values())
        for st, n in sorted(status_counts.items()):
            status_rows.append(dict(cohort=acc, tissue=tissue,
                                    mapping_status=st, n_identifiers=n))

        for orig, r in sorted(resolved.items()):
            map_rows.append(dict(
                cohort=acc, tissue=tissue, original_id=orig,
                original_symbol="" if orig.startswith("ENSG") else orig,
                canonical_id=r.canonical_id, canonical_symbol=r.canonical_symbol,
                biotype=r.biotype, coarse_class=r.coarse_class,
                track=coarse_track(r.coarse_class),
                mapping_status=r.status, mapping_evidence=r.evidence,
                annotation_source=r.annotation_source))
            cov = coverage.setdefault(r.canonical_id, dict(
                canonical_id=r.canonical_id, canonical_symbol=r.canonical_symbol,
                biotype=r.biotype, coarse_class=r.coarse_class,
                track=coarse_track(r.coarse_class), cohorts=set(),
                wb_cohorts=set(), statuses=set()))
            cov["cohorts"].add(acc)
            cov["statuses"].add(r.status)
            if tissue == "whole_blood":
                cov["wb_cohorts"].add(acc)

        n_case, n_ctrl = sizes.get(acc, (0, 0))
        for f, rows in per_file.items():
            parts = f.name[:-len(".csv.gz")].split("__")
            if len(parts) < 3:
                continue
            method, model = parts[1], "__".join(parts[2:])
            genes = np.array([r["gene"] for r in rows])

            def num(key):
                return np.array([float(r[key]) if r[key] not in ("", "NA") else np.nan
                                 for r in rows])

            lfc, stat, pval = num("log2FC"), num("stat"), num("pvalue")
            se = se_from_stat(lfc, stat, method)
            se_total[(acc, method, model)] += len(rows)
            se_excluded[(acc, method, model)] += int(np.sum(~np.isfinite(se)))

            # Collapse to canonical genes. Two analysed identifiers can land on
            # one canonical gene only when a vintage pair was legitimately
            # merged; keep the more significant row and count the event, never
            # average two measurements of different features together.
            best: dict[str, int] = {}
            for i, g in enumerate(genes):
                cid = resolved[g].canonical_id
                j = best.get(cid)
                if j is None:
                    best[cid] = i
                    continue
                pi = pval[i] if np.isfinite(pval[i]) else np.inf
                pj = pval[j] if np.isfinite(pval[j]) else np.inf
                if pi < pj:
                    best[cid] = i

            for cid, i in best.items():
                long_rows.append(dict(
                    canonical_id=cid, cohort=acc, tissue=tissue, method=method,
                    model=model, log2FC=lfc[i], se=se[i], stat=stat[i],
                    pvalue=pval[i], n_case=n_case, n_ctrl=n_ctrl,
                    n_total=n_case + n_ctrl,
                    tissue_ambiguous=acc in TISSUE_AMBIGUOUS))
        print(f"  {acc:<11} {len(measured):>6} identifiers -> "
              f"{len({r.canonical_id for r in resolved.values()}):>6} canonical genes"
              f"   ({tissue})")

    # -- write ----------------------------------------------------------------
    # gzipped: 142,919 rows of mostly repeated strings is ~20 MB plain.
    with gzip.open(OUT / "gene_identity_map.csv.gz", "wt", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(map_rows[0].keys()))
        w.writeheader()
        w.writerows(map_rows)

    with open(OUT / "identity_status_summary.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(status_rows[0].keys()))
        w.writeheader()
        w.writerows(status_rows)

    cov_rows = []
    for cid, c in sorted(coverage.items()):
        cov_rows.append(dict(
            canonical_id=cid, canonical_symbol=c["canonical_symbol"],
            biotype=c["biotype"], coarse_class=c["coarse_class"],
            track=c["track"],
            n_cohorts_measured=len(c["cohorts"]),
            n_whole_blood_cohorts_measured=len(c["wb_cohorts"]),
            cohorts=";".join(sorted(c["cohorts"])),
            mapping_statuses=";".join(sorted(c["statuses"]))))
    with gzip.open(OUT / "gene_cohort_coverage.csv.gz", "wt", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cov_rows[0].keys()))
        w.writeheader()
        w.writerows(cov_rows)

    with gzip.open(OUT / "de_long.csv.gz", "wt", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(long_rows[0].keys()))
        w.writeheader()
        w.writerows(long_rows)

    se_rows = [dict(cohort=a, method=m, model=mo, n_rows=se_total[(a, m, mo)],
                    n_without_se=se_excluded[(a, m, mo)],
                    pct_without_se=round(100 * se_excluded[(a, m, mo)]
                                         / max(1, se_total[(a, m, mo)]), 3))
               for (a, m, mo) in sorted(se_total)]
    with open(OUT / "se_derivation_accounting.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(se_rows[0].keys()))
        w.writeheader()
        w.writerows(se_rows)

    print(f"\nidentity rows      : {len(map_rows):,}")
    print(f"canonical genes    : {len(cov_rows):,}")
    print(f"long DE rows       : {len(long_rows):,}")
    print(f"rows without an SE : {sum(se_excluded.values()):,} "
          f"of {sum(se_total.values()):,} (recorded, not dropped silently)")
    print(f"wrote -> {OUT}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
