#!/usr/bin/env python3
"""
redundancy.py — collapse related HOCOMOCO models so that similar matrices are
not counted as independent biological discoveries.

WHY THIS IS NEEDED HERE. HOCOMOCO v11 ships several models per transcription
factor (`NR1H4_HUMAN.H11MO.0.B` and `.1.B`), and whole structural families bind
near-identical sequence (the HOX models, the SOX models, the nuclear receptors'
shared AGGTCA half-site). The original analysis reported motif models as if each
were a separate observation. Stage 8 had to learn the same lesson for pathway
terms, where 136 "significant" Reactome pathways turned out to be 22 clusters.

TWO LEVELS, BOTH REPORTED.
  `tf`       - models of the same transcription factor, from the model id.
  `pwm`      - models whose matrices are similar, by maximum Pearson correlation
               over all ungapped offsets and both orientations, at a documented
               threshold. This is what catches different factors with the same
               binding preference.

The similarity measure and the threshold are fixed here, in advance. Clusters,
not matrices, are what the report treats as findings.
"""
from __future__ import annotations

import numpy as np

#: Minimum offset overlap when comparing two matrices of different length.
MIN_OVERLAP = 6
#: Matrices correlating at or above this are placed in one cluster.
PWM_SIMILARITY_THRESHOLD = 0.80


def _norm(mat: np.ndarray) -> np.ndarray:
    """Centre each position so correlation is computed on information, not bias."""
    return mat - mat.mean(axis=1, keepdims=True)


def pwm_similarity(a: np.ndarray, b: np.ndarray,
                   min_overlap: int = MIN_OVERLAP) -> float:
    """Max Pearson correlation over all ungapped offsets and both orientations.

    Compares `a` against `b` and against the reverse complement of `b`, sliding
    one past the other, scoring only the overlapping positions. Returns the best
    correlation found, or 0.0 if no offset achieves `min_overlap`.
    """
    best = 0.0
    # A matrix shorter than `min_overlap` could never be compared at all, so the
    # requirement is capped at the shorter of the two. HOCOMOCO v11's shortest
    # model is 7 bp so this never binds in production, but it stops the function
    # from silently returning 0.0 for a short matrix.
    min_overlap = min(min_overlap, a.shape[0], b.shape[0])
    for mat in (b, b[::-1, ::-1]):
        A, B = _norm(a), _norm(mat)
        la, lb = A.shape[0], B.shape[0]
        for off in range(-(lb - min_overlap), la - min_overlap + 1):
            s_a = max(0, off)
            s_b = max(0, -off)
            n = min(la - s_a, lb - s_b)
            if n < min_overlap:
                continue
            x = A[s_a:s_a + n].ravel()
            y = B[s_b:s_b + n].ravel()
            sx, sy = x.std(), y.std()
            if sx < 1e-12 or sy < 1e-12:
                continue
            r = float(np.dot(x - x.mean(), y - y.mean()) / (len(x) * sx * sy))
            best = max(best, r)
    return best


def cluster_by_similarity(motifs: dict[str, np.ndarray],
                          threshold: float = PWM_SIMILARITY_THRESHOLD,
                          ) -> dict[str, int]:
    """Single-linkage clustering of matrices on `pwm_similarity`.

    Deterministic: names are processed in sorted order and cluster ids are
    renumbered by the sorted name of each cluster's first member.
    """
    names = sorted(motifs)
    parent = {n: n for n in names}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i, a in enumerate(names):
        for b in names[i + 1:]:
            if find(a) == find(b):
                continue
            if pwm_similarity(motifs[a], motifs[b]) >= threshold:
                parent[find(b)] = find(a)

    groups: dict[str, list[str]] = {}
    for n in names:
        groups.setdefault(find(n), []).append(n)
    ordered = sorted(groups.values(), key=lambda g: sorted(g)[0])
    return {n: i for i, g in enumerate(ordered, start=1) for n in g}


def tf_of(motif_name: str) -> str:
    """Transcription factor from a HOCOMOCO model id."""
    return motif_name.split("_")[0]


def summarise_clusters(motif_names, pwm_cluster: dict[str, int]) -> list[dict]:
    """One row per PWM-similarity cluster present in `motif_names`."""
    by_cluster: dict[int, list[str]] = {}
    for n in sorted(motif_names):
        by_cluster.setdefault(pwm_cluster.get(n, -1), []).append(n)
    rows = []
    for cid, members in sorted(by_cluster.items()):
        tfs = sorted({tf_of(m) for m in members})
        rows.append({"pwm_cluster": cid, "n_models": len(members),
                     "n_distinct_tfs": len(tfs),
                     "transcription_factors": ";".join(tfs),
                     "models": ";".join(members)})
    return rows
