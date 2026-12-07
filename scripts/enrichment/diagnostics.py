#!/usr/bin/env python3
"""
diagnostics.py — the checks that decide whether an enrichment result means
anything, added because the first Stage 8 run produced a result that the
leave-one-gene-out test passed and that is nevertheless almost entirely an
artefact.

WHAT THE FIRST RUN SHOWED. Gene set S2 (the 99 Stage 6 significant
protein-coding genes) returned **136 significant Reactome pathways**. 112 of
them contain the *identical* seven genes - H2AC14, H2AC8, H2BC10, H3C12, H3C13,
H3C3, H4C1 - the replication-dependent histone cluster, which Reactome assigns
to every chromatin, rRNA-transcription and DNA-methylation pathway. Those 136
pathways are one observation about one gene family, not 136 findings.

The leave-one-gene-out diagnostic in `ora.py` correctly reported
`single_gene_driven = False` for them: removing any one of seven histone genes
leaves six, and significance holds. That is exactly why leave-one-out is not
sufficient, and why the two diagnostics here exist:

`term_redundancy`  collapses significant terms that rest on the same genes, so a
                   count of terms can never be mistaken for a count of findings.
`family_drivers`   removes a whole HGNC gene family at once and re-adjusts the
                   family, catching the case leave-one-out cannot see.
`leave_subset_out` removes a named gene subset, used to ask whether S1's
                   neutrophil-granule signal depends on the two genes it shares
                   with the Stage 7 positive control (CAMP, MMP8).

All three recompute the whole BH family, because dropping input genes changes
every term's overlap and therefore the adjustment itself.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "meta_analysis"))

from meta_core import benjamini_hochberg  # noqa: E402
import ora  # noqa: E402


# --------------------------------------------------------------------------- #
# 1. Term redundancy
# --------------------------------------------------------------------------- #
def term_redundancy(tested: pd.DataFrame, jaccard_threshold: float = 0.8,
                    ) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Group significant terms that rest on the same input genes.

    Returns (per_term, per_combination). `per_term` adds a redundancy cluster id
    and the exact gene signature; `per_combination` reports how many genuinely
    distinct gene signatures underlie the significant terms of each
    (gene set x database x background).

    Clustering is single-linkage on the Jaccard similarity of the terms' input
    gene sets, at a threshold fixed here. Terms with an identical gene list
    always land in the same cluster regardless of threshold.
    """
    if tested.empty or "significant" not in tested:
        return pd.DataFrame(), pd.DataFrame()

    sig = tested[tested.significant].copy()
    if sig.empty:
        return pd.DataFrame(), pd.DataFrame()

    sig["gene_signature"] = sig.input_genes.fillna("").map(
        lambda s: ";".join(sorted(s.split(";"))) if s else "")

    per_term_rows, per_combo_rows = [], []
    for (gs, db, bg), d in sig.groupby(["gene_set", "database", "background"]):
        sets = [frozenset(s.split(";")) if s else frozenset()
                for s in d.gene_signature]
        n = len(sets)
        # single-linkage clustering via union-find
        parent = list(range(n))

        def find(i: int) -> int:
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i

        for i in range(n):
            for j in range(i + 1, n):
                u = len(sets[i] | sets[j])
                if u and len(sets[i] & sets[j]) / u >= jaccard_threshold:
                    ri, rj = find(i), find(j)
                    if ri != rj:
                        parent[rj] = ri

        labels = [find(i) for i in range(n)]
        remap = {old: k for k, old in enumerate(sorted(set(labels)), start=1)}
        cluster_ids = [f"{gs}|{db}|{bg}|C{remap[l]}" for l in labels]

        d = d.assign(redundancy_cluster=cluster_ids)
        per_term_rows.append(d)

        all_genes = sorted(set().union(*sets)) if sets else []
        sig_counts = d.gene_signature.value_counts()
        per_combo_rows.append({
            "gene_set": gs, "database": db, "background": bg,
            "n_significant_terms": n,
            "n_distinct_gene_signatures": int(d.gene_signature.nunique()),
            "n_redundancy_clusters": len(set(labels)),
            "largest_cluster_n_terms": int(pd.Series(labels).value_counts().iloc[0]),
            "n_distinct_input_genes_involved": len(all_genes),
            "most_repeated_signature_n_terms": int(sig_counts.iloc[0]),
            "most_repeated_signature": sig_counts.index[0],
            "input_genes_involved": ";".join(all_genes),
        })

    per_term = pd.concat(per_term_rows, ignore_index=True)
    per_combo = pd.DataFrame(per_combo_rows).sort_values(
        ["gene_set", "database", "background"]).reset_index(drop=True)
    return per_term, per_combo


def _family_from_tested(tested: pd.DataFrame, term_genes: dict[str, set[str]],
                        bg: set[str]) -> tuple[list[str], list[frozenset[str]], np.ndarray]:
    """The BH family that was actually tested for one combination.

    Taken from `tested`, which holds every term that passed the size and
    overlap filters in the primary run. Using it keeps a re-adjusted p-value
    comparable with the one it is being compared against.
    """
    family_ids = list(dict.fromkeys(tested.term_id))
    sets = [frozenset(term_genes.get(t, set()) & bg) for t in family_ids]
    Kk = np.asarray([len(s) for s in sets], dtype=np.int64)
    return family_ids, sets, Kk


# --------------------------------------------------------------------------- #
# 2. Gene-family drivers
# --------------------------------------------------------------------------- #
def load_gene_families(hgnc_path: Path | str = Path("data/reference/hgnc_complete_set.txt"),
                       ) -> dict[str, set[str]]:
    """HGNC gene_group -> member symbols. Authoritative, not pattern-matched."""
    h = pd.read_csv(hgnc_path, sep="\t", dtype=str, low_memory=False)
    h = h[h.status.eq("Approved")]
    fams: dict[str, set[str]] = {}
    for sym, raw in zip(h.symbol, h.gene_group):
        if not isinstance(raw, str) or not raw.strip():
            continue
        for token in (t.strip() for t in raw.split("|")):
            if token:
                fams.setdefault(token, set()).add(sym)
    return fams


def family_drivers(
    tested: pd.DataFrame,
    input_genes: set[str],
    term_genes: dict[str, set[str]],
    background: set[str],
    families: dict[str, set[str]],
    *,
    min_share: float = 0.5,
) -> pd.DataFrame:
    """For each significant term: does one HGNC gene family carry it?

    The dominant family is the gene_group contributing the most of that term's
    input genes (ties broken by the smaller family, then by name, so the result
    is deterministic). A term is `single_family_driven` when that family
    supplies at least `min_share` of its input genes **and** removing the whole
    family from the input set lifts the re-adjusted p above alpha.
    """
    if tested.empty:
        return pd.DataFrame()
    sig = tested[tested.significant]
    if sig.empty:
        return pd.DataFrame()

    bg = set(background)
    genes = sorted(set(input_genes) & bg)
    N, n = len(bg), len(genes)

    # THE FAMILY IS THE ONE THAT WAS ACTUALLY TESTED. `tested` carries every
    # term that passed the size AND overlap filters in the primary run, and its
    # p_adj came from BH over exactly those terms. Re-deriving the family from
    # the size filter alone would re-adjust against thousands of extra terms and
    # make every result look fragile for a purely bookkeeping reason - which is
    # what an earlier version of this function did.
    family_ids, sets, Kk = _family_from_tested(tested, term_genes, bg)
    pos = {t: j for j, t in enumerate(family_ids)}

    # Cache the re-adjusted family for each candidate family removal.
    adj_cache: dict[str, np.ndarray] = {}

    def readjust_without(removed: set[str]) -> np.ndarray:
        key = ";".join(sorted(removed))
        if key in adj_cache:
            return adj_cache[key]
        kept = frozenset(g for g in genes if g not in removed)
        n2 = len(kept)
        if n2 <= 0:
            out = np.ones(len(family_ids))
        else:
            k2 = np.asarray([len(s & kept) for s in sets], dtype=np.int64)
            out = benjamini_hochberg(stats.hypergeom.sf(k2 - 1, N, Kk, n2))
        adj_cache[key] = out
        return out

    rows = []
    for _, r in sig.iterrows():
        term_inputs = set(str(r.input_genes).split(";")) if r.input_genes else set()
        if not term_inputs or r.term_id not in pos:
            continue
        counts = []
        for fam, members in families.items():
            shared = term_inputs & members
            if len(shared) >= 2:
                counts.append((len(shared), -len(members), fam, shared))
        if not counts:
            rows.append({"gene_set": r.gene_set, "database": r.database,
                         "background": r.background, "term_id": r.term_id,
                         "term_name": r.term_name,
                         "n_input_genes": int(r.n_input_genes),
                         "dominant_family": "", "n_from_dominant_family": 0,
                         "family_share": 0.0, "p_adj_without_family": float(r.p_adj_BH),
                         "single_family_driven": False})
            continue
        counts.sort(key=lambda x: (-x[0], x[1], x[2]))
        n_shared, _, fam, _shared = counts[0]
        share = n_shared / len(term_inputs)
        adj = readjust_without(families[fam])
        p_without = float(adj[pos[r.term_id]])
        rows.append({
            "gene_set": r.gene_set, "database": r.database,
            "background": r.background, "term_id": r.term_id,
            "term_name": r.term_name, "n_input_genes": int(r.n_input_genes),
            "dominant_family": fam, "n_from_dominant_family": int(n_shared),
            "family_share": float(share),
            "p_adj_without_family": p_without,
            "single_family_driven": bool(share >= min_share and p_without >= ora.ALPHA),
        })
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- #
# 3. Leave-a-named-subset-out
# --------------------------------------------------------------------------- #
def leave_subset_out(
    tested: pd.DataFrame,
    input_genes: set[str],
    term_genes: dict[str, set[str]],
    background: set[str],
    removed: set[str],
    *,
    subset_label: str,
) -> pd.DataFrame:
    """Re-adjust the whole family with `removed` dropped from the input set.

    Used to ask whether S1's granule signal survives removing CAMP and MMP8,
    the only two genes S1 shares with the Stage 7 PC-B positive control - i.e.
    whether the convergence with the external IMI-DIRECT finding is carried by
    the overlap or is independent of it.
    """
    if tested.empty:
        return pd.DataFrame()
    sig = tested[tested.significant]
    if sig.empty:
        return pd.DataFrame()

    bg = set(background)
    genes = sorted(set(input_genes) & bg)
    kept = frozenset(g for g in genes if g not in removed)
    N, n2 = len(bg), len(kept)

    # Same rule as family_drivers: re-adjust within the family that was tested.
    family_ids, sets, Kk = _family_from_tested(tested, term_genes, bg)
    pos = {t: j for j, t in enumerate(family_ids)}

    k2 = np.asarray([len(s & kept) for s in sets], dtype=np.int64)
    p2 = stats.hypergeom.sf(k2 - 1, N, Kk, n2) if n2 > 0 else np.ones(len(family_ids))
    a2 = benjamini_hochberg(p2)

    rows = []
    for _, r in sig.iterrows():
        if r.term_id not in pos:
            continue
        j = pos[r.term_id]
        term_inputs = set(str(r.input_genes).split(";")) if r.input_genes else set()
        rows.append({
            "gene_set": r.gene_set, "database": r.database,
            "background": r.background, "term_id": r.term_id,
            "term_name": r.term_name, "subset_removed": subset_label,
            "genes_removed": ";".join(sorted(removed & set(genes))),
            "n_input_genes_before": int(r.n_input_genes),
            "n_input_genes_after": int(k2[j]),
            "n_set_before": len(genes), "n_set_after": n2,
            "p_adj_before": float(r.p_adj_BH), "p_adj_after": float(a2[j]),
            "still_significant": bool(a2[j] < ora.ALPHA),
        })
    return pd.DataFrame(rows)
