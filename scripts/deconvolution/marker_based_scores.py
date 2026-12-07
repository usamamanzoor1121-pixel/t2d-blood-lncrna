#!/usr/bin/env python3
"""
marker_based_scores.py
======================
Computes the neutrophil surrogate score the review specifies by name
(FCGR3B / CXCR2 / CSF3R, Phase 2.1 tier-3 fallback), plus a small panel of
canonical lineage markers used only as an INDEPENDENT CHECK on the xCell
enrichment scores computed separately.

What this is and is not. These are marker-gene z-score averages, not
deconvolution: they estimate *relative* abundance of a lineage across samples
within a cohort, never an absolute fraction, and they cannot separate closely
related populations. The review labels this tier "approximate" and that label is
carried through every output here. The value of computing it is that it needs no
external reference matrix at all, so it is immune to the reference-choice problem
that makes tier 1 and tier 2 hard, and it therefore makes an honest corroborating
check on whatever reference-based method is used.

Normalisation matches the DE step exactly (median-of-ratios then log2(x+1) for
count cohorts; log2(x+1) only for the already-normalised ones), per the review's
"estimate proportions per sample on the same normalized matrices used for DEG
testing".

Symbol vintages are handled. Stage 3 established that these cohorts do not share a
gene-symbol namespace, so each marker is looked up under its current HGNC symbol
AND its previous symbols (e.g. CXCR2 was IL8RB); which alias actually matched is
recorded per cohort rather than assumed.

Outputs: results/revised/deconvolution/marker_scores_per_sample.csv
         results/revised/deconvolution/marker_scores_group_tests.csv
         results/revised/deconvolution/marker_scores_summary.txt
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PROC = Path("data/processed")
OUT = Path("results/revised/deconvolution")
HGNC = Path("data/reference/hgnc_complete_set.txt")

COHORTS = ["GSE221521", "GSE280402", "GSE154881", "GSE153315",
           "GSE185011", "GSE184050", "GSE181143", "GSE114192"]
ALREADY_NORMALISED = {"GSE185011", "GSE184050"}   # mirrors 02_meta_analysis_deg.py

# The review names exactly these three for the neutrophil surrogate.
NEUTROPHIL_SURROGATE = ["FCGR3B", "CXCR2", "CSF3R"]

# Canonical lineage markers, used ONLY to cross-check reference-based estimates.
# Deliberately small and textbook; not a deconvolution signature.
LINEAGE_MARKERS = {
    "neutrophil_surrogate": NEUTROPHIL_SURROGATE,
    "T_cell": ["CD3D", "CD3E", "CD2", "TRAC"],
    "CD8_T_cell": ["CD8A", "CD8B"],
    "B_cell": ["MS4A1", "CD79A", "CD79B"],
    "NK_cell": ["NKG7", "GNLY", "KLRD1"],
    "monocyte": ["CD14", "LYZ", "VCAN", "FCN1"],
    "dendritic_cell": ["FCER1A", "CLEC10A"],
    "platelet": ["PPBP", "PF4", "ITGA2B"],
    "erythrocyte": ["HBB", "HBA1", "ALAS2"],
}

# Tissue note carried into every output row: whole-blood-oriented markers are not
# interpretable the same way in a mononuclear-cell preparation.
TISSUE = {
    "GSE185011": "PBMC (mononuclear only - no granulocytes by preparation)",
}


def load_hgnc_aliases() -> dict[str, set[str]]:
    """current symbol -> {current symbol, previous symbols, alias symbols}."""
    out: dict[str, set[str]] = {}
    if not HGNC.exists():
        return out
    h = pd.read_csv(HGNC, sep="\t", dtype=str, low_memory=False)
    h = h[h["status"] == "Approved"]
    for r in h.itertuples(index=False):
        names = {r.symbol}
        for field in ("prev_symbol", "alias_symbol"):
            v = getattr(r, field)
            if isinstance(v, str) and v.strip():
                names.update(x.strip() for x in v.split("|") if x.strip())
        out[r.symbol] = names
    return out


def read_expr(acc: str) -> pd.DataFrame:
    path = PROC / f"{acc}_expr.csv"
    df = pd.read_csv(path, index_col=0)
    df = df[df.index.notna()]
    return df.groupby(level=0).sum()


def median_of_ratios(counts: pd.DataFrame) -> pd.DataFrame:
    lc = np.log(counts.replace(0, np.nan))
    gm = lc.mean(axis=1)
    finite = gm.replace([np.inf, -np.inf], np.nan).notna()
    ratios = lc.loc[finite].sub(gm.loc[finite], axis=0)
    sf = np.exp(ratios.median(axis=0)).replace(0, np.nan).fillna(1.0)
    return counts.div(sf, axis=1)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    aliases = load_hgnc_aliases()
    lines: list[str] = []

    def emit(s=""):
        print(s)
        lines.append(s)

    per_sample_frames, test_rows, resolution_rows = [], [], []

    for acc in COHORTS:
        expr = read_expr(acc)
        meta = pd.read_csv(PROC / f"{acc}_meta.csv", index_col=0)
        samples = [s for s in expr.columns if s in meta.index]
        expr = expr[samples]
        diag = meta.loc[samples, "diagnosis"]

        e = expr if acc in ALREADY_NORMALISED else median_of_ratios(expr)
        el = np.log2(e + 1)

        scores = pd.DataFrame(index=samples)
        for panel, genes in LINEAGE_MARKERS.items():
            found, missing = [], []
            for g in genes:
                candidates = aliases.get(g, {g}) | {g}
                hit = next((c for c in candidates if c in el.index), None)
                if hit is None:
                    missing.append(g)
                else:
                    found.append((g, hit))
                    resolution_rows.append({
                        "cohort": acc, "panel": panel, "requested_symbol": g,
                        "matched_symbol": hit,
                        "matched_via": "exact" if hit == g else "hgnc_alias",
                    })
            for g in missing:
                resolution_rows.append({
                    "cohort": acc, "panel": panel, "requested_symbol": g,
                    "matched_symbol": "", "matched_via": "NOT FOUND",
                })
            if not found:
                scores[panel] = np.nan
                continue
            # z-score each marker within the cohort, then average -> a relative,
            # within-cohort abundance score. Never comparable across cohorts as an
            # absolute value, which is why every downstream use is within-cohort.
            sub = el.loc[[h for _, h in found]]
            z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0, np.nan), axis=0)
            scores[panel] = z.mean(axis=0)
            scores[f"{panel}__n_markers_found"] = len(found)

        scores["cohort"] = acc
        scores["diagnosis"] = diag.values
        scores["sample_id"] = samples
        scores["tissue_note"] = TISSUE.get(acc, "whole blood (per GEO tissue field)")
        per_sample_frames.append(scores.reset_index(drop=True))

        for panel in LINEAGE_MARKERS:
            if panel not in scores or scores[panel].isna().all():
                continue
            a = scores.loc[scores.diagnosis == "T2D", panel].dropna()
            b = scores.loc[scores.diagnosis == "Control", panel].dropna()
            if len(a) < 3 or len(b) < 3:
                continue
            t, p = stats.ttest_ind(a, b, equal_var=False)
            # Hedges-corrected Cohen's d
            n1, n2 = len(a), len(b)
            sp = np.sqrt(((n1 - 1) * a.var(ddof=1) + (n2 - 1) * b.var(ddof=1)) / (n1 + n2 - 2))
            d = (a.mean() - b.mean()) / sp if sp > 0 else np.nan
            test_rows.append({
                "cohort": acc, "panel": panel,
                "n_markers_found": int(scores[f"{panel}__n_markers_found"].iloc[0])
                if f"{panel}__n_markers_found" in scores else 0,
                "mean_T2D": a.mean(), "mean_Control": b.mean(),
                "diff": a.mean() - b.mean(), "cohens_d": d,
                "welch_t": t, "pvalue": p,
                "tissue_note": TISSUE.get(acc, "whole blood"),
            })

    per_sample = pd.concat(per_sample_frames, ignore_index=True)
    tests = pd.DataFrame(test_rows)
    res = pd.DataFrame(resolution_rows)

    per_sample.to_csv(OUT / "marker_scores_per_sample.csv", index=False)
    tests.to_csv(OUT / "marker_scores_group_tests.csv", index=False)
    res.to_csv(OUT / "marker_symbol_resolution.csv", index=False)

    pd.set_option("display.width", 200, "display.max_columns", 40)
    emit("=" * 100)
    emit("MARKER-GENE LINEAGE SCORES  (approximate; relative within cohort, never absolute)")
    emit("=" * 100)
    emit("")
    emit("Marker symbol resolution across symbol vintages (Stage 3 showed the cohorts")
    emit("do not share a gene-symbol namespace):")
    notfound = res[res.matched_via == "NOT FOUND"]
    viaalias = res[res.matched_via == "hgnc_alias"]
    emit(f"  marker lookups attempted : {len(res):,}")
    emit(f"  matched exactly          : {int((res.matched_via=='exact').sum()):,}")
    emit(f"  matched via HGNC alias   : {len(viaalias):,}")
    emit(f"  not found in the matrix  : {len(notfound):,}")
    if len(viaalias):
        emit("  alias matches actually used:")
        for _, r in viaalias.drop_duplicates(["requested_symbol", "matched_symbol"]).iterrows():
            emit(f"    {r['requested_symbol']} -> {r['matched_symbol']}")
    if len(notfound):
        miss = notfound.groupby("requested_symbol")["cohort"].apply(
            lambda s: ",".join(sorted(s)))
        emit("  markers absent from some cohorts:")
        for g, c in miss.items():
            emit(f"    {g}: missing in {c}")

    emit("")
    emit("=" * 100)
    emit("NEUTROPHIL SURROGATE (FCGR3B / CXCR2 / CSF3R) — T2D vs Control, per cohort")
    emit("=" * 100)
    n = tests[tests.panel == "neutrophil_surrogate"]
    if len(n):
        emit(n[["cohort", "n_markers_found", "mean_T2D", "mean_Control", "diff",
                "cohens_d", "pvalue", "tissue_note"]].to_string(index=False))

    emit("")
    emit("=" * 100)
    emit("ALL LINEAGE PANELS — nominal group differences (uncorrected p)")
    emit("=" * 100)
    piv = tests.pivot_table(index="panel", columns="cohort", values="cohens_d")
    emit("Cohen's d (T2D - Control), positive = higher in T2D:")
    emit(piv.round(2).to_string())
    emit("")
    sig = tests[tests.pvalue < 0.05].sort_values("pvalue")
    emit(f"panel x cohort combinations with nominal p < 0.05: {len(sig)} of {len(tests)}")
    if len(sig):
        emit(sig[["cohort", "panel", "cohens_d", "pvalue"]].to_string(index=False))

    (OUT / "marker_scores_summary.txt").write_text("\n".join(lines), encoding="utf-8")
    print(f"\nwrote {OUT/'marker_scores_per_sample.csv'}")
    print(f"wrote {OUT/'marker_scores_group_tests.csv'}")
    print(f"wrote {OUT/'marker_symbol_resolution.csv'}")
    print(f"wrote {OUT/'marker_scores_summary.txt'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
