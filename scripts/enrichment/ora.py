#!/usr/bin/env python3
"""
ora.py — over-representation analysis against an explicitly restricted background.

THE ONE DESIGN DECISION THAT MATTERS. The background is passed in and is always
a real gene set, never "all human genes" by default. Every count reported
(`N`, `K`, `n`, `k`) is computed *after* intersecting with that background, so a
term's size and the input-set size both mean "within the universe that could
actually have produced this input". `docs/stage8_design.md` §2 fixes which
background belongs to which input.

STATISTICS. The p-value is the one-sided hypergeometric survival probability
P(X >= k), which is exactly Fisher's exact test against the "greater"
alternative on the same 2x2 table; `tests/test_stage8.py` asserts the two agree.
The survival form is used because it vectorises over tens of thousands of terms,
which is what makes the leave-one-gene-out driver diagnostic affordable.

MULTIPLE TESTING. BH is applied within one family per call, using this project's
own `meta_core.benjamini_hochberg`, and the realised family size is written into
every row. Families are never pooled across databases or across gene sets.

WHAT IS NOT DONE. No term is reported as a finding on a raw p-value. No
threshold is adjustable at call time to make a result appear - the term-size
window and the minimum overlap are module constants, fixed in the design
document before any result existed.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "meta_analysis"))
from meta_core import benjamini_hochberg  # noqa: E402

#: Term-size window and minimum overlap, fixed in docs/stage8_design.md §4.
MIN_TERM_SIZE = 5
MAX_TERM_SIZE = 500
MIN_OVERLAP = 2
#: Significance threshold for the adjusted p-value.
ALPHA = 0.05


def _restrict(term_genes: dict[str, set[str]], background: set[str],
              ) -> tuple[list[str], list[frozenset[str]], np.ndarray]:
    """Intersect every term with the background, keeping deterministic order."""
    ids, sets, sizes = [], [], []
    for tid in sorted(term_genes):
        g = frozenset(term_genes[tid] & background)
        ids.append(tid)
        sets.append(g)
        sizes.append(len(g))
    return ids, sets, np.asarray(sizes, dtype=np.int64)


def run_ora(
    input_genes: set[str],
    term_genes: dict[str, set[str]],
    background: set[str],
    term_meta: pd.DataFrame | None = None,
    *,
    gene_set_id: str,
    database: str,
    background_id: str,
    driver_diagnostic: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Run ORA for one (gene set x database x background) combination.

    Returns (tested, untested, accounting).

    `tested` carries one row per term that passed the size/overlap filters, with
    raw and BH-adjusted p-values, the enrichment ratio, the conditional-MLE odds
    ratio and its 95% CI, the realised BH family size, and - where the term is
    significant - whether a single input gene drives it.

    `untested` carries every term that was excluded, with the reason, so that
    nothing disappears silently.
    """
    bg = set(background)
    genes = sorted(set(input_genes) & bg)
    dropped = sorted(set(input_genes) - bg)

    N = len(bg)
    n = len(genes)
    gene_set = frozenset(genes)

    ids, sets, K = _restrict(term_genes, bg)
    k = np.asarray([len(s & gene_set) for s in sets], dtype=np.int64)

    size_ok = (K >= MIN_TERM_SIZE) & (K <= MAX_TERM_SIZE)
    overlap_ok = k >= MIN_OVERLAP
    keep = size_ok & overlap_ok

    accounting = {
        "gene_set": gene_set_id,
        "database": database,
        "background": background_id,
        "background_genes_total": N,
        "background_genes_with_annotation": len(set().union(*sets) if sets else set()),
        "input_genes_supplied": len(set(input_genes)),
        "input_genes_in_background": n,
        "input_genes_not_in_background": len(dropped),
        "input_genes_not_in_background_list": ";".join(dropped),
        "terms_available": len(ids),
        "terms_tested": int(keep.sum()),
        "terms_excluded_size": int((~size_ok).sum()),
        "terms_excluded_overlap": int((size_ok & ~overlap_ok).sum()),
    }
    # Input genes carrying no annotation at all in this database.
    annotated_anywhere = set().union(*sets) if sets else set()
    unannotated_inputs = sorted(gene_set - annotated_anywhere)
    accounting["input_genes_with_annotation"] = n - len(unannotated_inputs)
    accounting["input_genes_without_annotation"] = len(unannotated_inputs)
    accounting["input_genes_without_annotation_list"] = ";".join(unannotated_inputs)

    untested = pd.DataFrame({
        "term_id": [ids[i] for i in np.where(~keep)[0]],
        "n_genes_background": K[~keep],
        "n_input_genes": k[~keep],
        "reason": np.where(
            ~size_ok[~keep],
            np.where(K[~keep] < MIN_TERM_SIZE,
                     f"background size < {MIN_TERM_SIZE}",
                     f"background size > {MAX_TERM_SIZE}"),
            f"input overlap < {MIN_OVERLAP}"),
    })
    untested.insert(0, "gene_set", gene_set_id)
    untested.insert(1, "database", database)
    untested.insert(2, "background", background_id)

    if not keep.any() or n == 0:
        empty = pd.DataFrame(columns=[
            "gene_set", "database", "background", "term_id", "term_name",
            "n_input_genes", "n_input_total", "n_genes_background",
            "n_background_total", "input_genes", "expected_overlap",
            "enrichment_ratio", "odds_ratio", "or_ci_low", "or_ci_high",
            "p_raw", "p_adj_BH", "bh_family_size", "significant",
            "single_gene_driven"])
        return empty, untested, accounting

    idx = np.where(keep)[0]
    Kk, kk = K[idx], k[idx]
    p_raw = stats.hypergeom.sf(kk - 1, N, Kk, n)
    p_adj = benjamini_hochberg(p_raw)
    family = int(len(idx))

    expected = Kk * n / N
    with np.errstate(divide="ignore", invalid="ignore"):
        enrich = (kk / n) / (Kk / N)

    rows = []
    for j, i in enumerate(idx):
        tid = ids[i]
        shared = sorted(sets[i] & gene_set)
        # Conditional-MLE odds ratio with a 95% CI, on the same 2x2 table.
        table = [[int(kk[j]), int(n - kk[j])],
                 [int(Kk[j] - kk[j]), int(N - n - Kk[j] + kk[j])]]
        try:
            res = stats.contingency.odds_ratio(table, kind="conditional")
            or_val = float(res.statistic)
            ci = res.confidence_interval(confidence_level=0.95)
            or_lo, or_hi = float(ci.low), float(ci.high)
        except Exception:
            or_val = or_lo = or_hi = float("nan")
        rows.append({
            "gene_set": gene_set_id, "database": database,
            "background": background_id, "term_id": tid,
            "n_input_genes": int(kk[j]), "n_input_total": n,
            "n_genes_background": int(Kk[j]), "n_background_total": N,
            "input_genes": ";".join(shared),
            "expected_overlap": float(expected[j]),
            "enrichment_ratio": float(enrich[j]),
            "odds_ratio": or_val, "or_ci_low": or_lo, "or_ci_high": or_hi,
            "p_raw": float(p_raw[j]), "p_adj_BH": float(p_adj[j]),
            "bh_family_size": family,
            "significant": bool(p_adj[j] < ALPHA),
        })
    tested = pd.DataFrame(rows)

    if term_meta is not None and len(term_meta):
        names = dict(zip(term_meta.term_id, term_meta.term_name))
        tested.insert(4, "term_name", tested.term_id.map(names).fillna(tested.term_id))
    else:
        tested.insert(4, "term_name", tested.term_id)

    tested["single_gene_driven"] = _driver_flags(
        tested, ids, sets, K, keep, genes, N, n) if driver_diagnostic else pd.NA

    return tested.sort_values(["p_adj_BH", "p_raw", "term_id"]).reset_index(drop=True), \
        untested, accounting


def _driver_flags(tested: pd.DataFrame, ids, sets, K, keep,
                  genes: list[str], N: int, n: int) -> pd.Series:
    """For each significant term, is its significance lost by removing one gene?

    The whole BH family is recomputed with the gene removed, because dropping an
    input gene changes every term's overlap and therefore the family's own
    adjustment - re-adjusting one term alone would understate the effect.
    """
    flags = pd.Series(False, index=tested.index, dtype=object)
    sig_mask = tested.significant.to_numpy()
    if not sig_mask.any():
        flags[:] = pd.NA
        return flags

    idx = np.where(keep)[0]
    Kk = K[idx]
    sig_terms = set(tested.loc[sig_mask, "term_id"])
    term_pos = {ids[i]: j for j, i in enumerate(idx)}
    lost: dict[str, bool] = {t: False for t in sig_terms}

    base_k = np.asarray([len(sets[i] & frozenset(genes)) for i in idx], dtype=np.int64)
    for g in genes:
        has_g = np.asarray([g in sets[i] for i in idx], dtype=bool)
        k2 = base_k - has_g.astype(np.int64)
        n2 = n - 1
        if n2 <= 0:
            continue
        p2 = stats.hypergeom.sf(k2 - 1, N, Kk, n2)
        a2 = benjamini_hochberg(p2)
        for t in sig_terms:
            if not lost[t] and a2[term_pos[t]] >= ALPHA:
                lost[t] = True

    flags[:] = pd.NA
    for i, (t, s) in enumerate(zip(tested.term_id, sig_mask)):
        if s:
            flags.iloc[i] = bool(lost[t])
    return flags


def run_rank_based(
    ranking: pd.Series,
    term_genes: dict[str, set[str]],
    background: set[str],
    term_meta: pd.DataFrame | None = None,
    *,
    gene_set_id: str,
    database: str,
    background_id: str,
) -> pd.DataFrame:
    """Rank-based complement: Mann-Whitney U of a term's genes vs the rest.

    Independent of the significance cut that defined the ORA input sets, which
    is why review item 5.1 asks for it. `ranking` is a gene-indexed statistic
    (here the Stage 6 fixed-effect z), restricted to `background`.
    """
    r = ranking[ranking.index.isin(background)].dropna()
    if r.empty:
        return pd.DataFrame()
    bg = set(r.index)
    ids, sets, K = _restrict(term_genes, bg)
    keep = (K >= MIN_TERM_SIZE) & (K <= MAX_TERM_SIZE)

    rows = []
    values = r.to_dict()
    for i in np.where(keep)[0]:
        inside = [values[g] for g in sets[i]]
        outside_n = len(r) - len(inside)
        if len(inside) < MIN_TERM_SIZE or outside_n < MIN_TERM_SIZE:
            continue
        outside = [v for g, v in values.items() if g not in sets[i]]
        u, p = stats.mannwhitneyu(inside, outside, alternative="two-sided")
        rows.append({
            "gene_set": gene_set_id, "database": database,
            "background": background_id, "term_id": ids[i],
            "n_genes_background": int(K[i]),
            "median_in_set": float(np.median(inside)),
            "median_outside": float(np.median(outside)),
            "u_statistic": float(u), "p_raw": float(p),
        })
    if not rows:
        return pd.DataFrame()
    out = pd.DataFrame(rows)
    out["p_adj_BH"] = benjamini_hochberg(out.p_raw.to_numpy())
    out["bh_family_size"] = len(out)
    out["significant"] = out.p_adj_BH < ALPHA
    if term_meta is not None and len(term_meta):
        names = dict(zip(term_meta.term_id, term_meta.term_name))
        out.insert(4, "term_name", out.term_id.map(names).fillna(out.term_id))
    return out.sort_values(["p_adj_BH", "p_raw", "term_id"]).reset_index(drop=True)
