#!/usr/bin/env python3
"""
motif_core.py — MEME parsing, PWM scanning and sequence backgrounds.

TWO SCANNERS, DELIBERATELY.

`scan_original` delegates to the **original** `04_motif_analysis.py` by loading
that file directly, exactly as `04b_motif_scan_remaining.py` already does. Track
A's claim of *exact reproduction* rests on executing the original code path, not
on a re-implementation that is believed to be equivalent.

`max_score_fractions` is a vectorised re-implementation used for everything else,
because the background work needs thousands of sequences x 769 motifs and the
original pure-Python scanner costs ~14 s per sequence. It is asserted equal to
`scan_original` to within 1e-9 in tests/test_stage9.py; if that assertion ever
fails, the fast path is wrong and the slow path is the authority.

WHAT THE SCORE MEANS. Both return `score / max_achievable_score` for the single
best-scoring position on either strand - the original's `score_frac_of_max`. It
is NOT a p-value and NOT a log-odds cutoff. The audit (docs/stage9_motif_audit.md
section 4.2) shows why that matters: 58-80 of 769 motifs reach 0.85 in every
2.2 kb promoter tested, and 86 of the 90 originally reported hits are saturated
at exactly 1.0.

DETERMINISM. Every function is a pure function of (sequence, matrices, seed).
Shuffles draw from an explicitly seeded `numpy.random.Generator`, so a re-run
reproduces the same background ensemble.
"""
from __future__ import annotations

import hashlib
import importlib.util
import re
from functools import lru_cache
from pathlib import Path

import numpy as np

REF = Path("data/reference")
MEME_FILE = REF / "HOCOMOCOv11_meme.txt"

#: The original threshold, retained as primary for comparability.
DEFAULT_THRESHOLD = 0.85
#: Pre-specified threshold sweep (docs/stage9_motif_audit.md section 7).
THRESHOLD_SWEEP = (0.80, 0.85, 0.90, 0.95)

_BASE_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}
#: 4 encodes "not ACGT"; any window containing it scores -inf, as in the original.
_ENCODE = np.full(256, 4, dtype=np.int8)
for _b, _i in _BASE_IDX.items():
    _ENCODE[ord(_b)] = _i
    _ENCODE[ord(_b.lower())] = _i


# --------------------------------------------------------------------------- #
# The original code path, loaded rather than re-implemented
# --------------------------------------------------------------------------- #
@lru_cache(maxsize=1)
def original_module(path: str = "04_motif_analysis.py"):
    """Load the original motif script as a module (the 04b precedent)."""
    spec = importlib.util.spec_from_file_location("motif_analysis_original", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def scan_original(seq: str, pwm: np.ndarray) -> tuple[float, float, int, str]:
    """`04_motif_analysis.py::scan_sequence`, unmodified."""
    return original_module().scan_sequence(seq, pwm)


def parse_meme_original(path: Path | str = MEME_FILE) -> dict[str, np.ndarray]:
    """`04_motif_analysis.py::parse_meme_motifs`, unmodified.

    Used for Track A so that even the motif-parsing step is the original one.
    """
    return original_module().parse_meme_motifs(Path(path))


# --------------------------------------------------------------------------- #
# Vectorised scanner
# --------------------------------------------------------------------------- #
def encode(seq: str) -> np.ndarray:
    """ACGT -> 0..3, anything else -> 4."""
    return _ENCODE[np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)]


def log_odds(pwm: np.ndarray, bg: float = 0.25, pseudocount: float = 0.01,
             ) -> np.ndarray:
    """The original's log-odds transform, kept identical.

    log2((p + 0.01) / (1 + 4*0.01) / 0.25). The normalisation by
    (1 + 4*pseudocount) is the original's; it is preserved rather than
    "corrected", because Track A must reproduce the original numbers and the
    constant cancels out of `score / max_achievable_score` anyway.
    """
    return np.log2((pwm + pseudocount) / (1 + 4 * pseudocount) / bg)


def _revcomp_pwm(pwm: np.ndarray) -> np.ndarray:
    """Reverse-complement a probability matrix (reverse rows, swap A<->T, C<->G).

    Scanning the reverse complement of a sequence with a PWM is equivalent to
    scanning the forward sequence with the reverse-complemented PWM, which is
    what lets both strands be done in one pass.
    """
    return pwm[::-1, ::-1]


def max_score_fraction(seq_idx: np.ndarray, pwm: np.ndarray,
                       bg: float = 0.25, pseudocount: float = 0.01) -> float:
    """Best `score / max_achievable` over both strands of one sequence."""
    lp = log_odds(pwm, bg, pseudocount)
    max_possible = lp.max(axis=1).sum()
    if max_possible <= 0:
        return 0.0
    best = -np.inf
    for mat in (lp, log_odds(_revcomp_pwm(pwm), bg, pseudocount)):
        L = mat.shape[0]
        n = seq_idx.size - L + 1
        if n <= 0:
            continue
        win = np.lib.stride_tricks.sliding_window_view(seq_idx, L)
        # Windows containing a non-ACGT base are invalid, as in the original.
        ok = (win < 4).all(axis=1)
        if not ok.any():
            continue
        w = win[ok]
        sc = mat[np.arange(L), w].sum(axis=1)
        if sc.size:
            best = max(best, float(sc.max()))
    if not np.isfinite(best):
        return float("-inf")
    return best / max_possible


def max_score_fractions(seq: str, motifs: dict[str, np.ndarray],
                        bg: float = 0.25, pseudocount: float = 0.01,
                        ) -> dict[str, float]:
    """`max_score_fraction` for every motif against one sequence.

    Motifs are grouped by length so the sliding-window view and its validity
    mask are built once per distinct length rather than once per motif and
    strand. With 769 motifs spanning lengths 7-25 that is ~19 window builds
    instead of ~1,540, which is what makes the shuffle backgrounds affordable.
    Numerically identical to calling `max_score_fraction` per motif.
    """
    idx = encode(seq)
    by_len: dict[int, list[tuple[str, np.ndarray, float]]] = {}
    for name, pwm in motifs.items():
        lp = log_odds(pwm, bg, pseudocount)
        max_possible = lp.max(axis=1).sum()
        by_len.setdefault(lp.shape[0], []).append((name, lp, max_possible))
        rc = log_odds(_revcomp_pwm(pwm), bg, pseudocount)
        by_len.setdefault(rc.shape[0], []).append((name, rc, max_possible))

    # A window's score is a sum of L per-position lookups. Accumulating it as L
    # shifted vector adds over the whole sequence is far cheaper than building
    # an (n_windows x L) view and gathering from it: 13 contiguous adds instead
    # of ~28,000 scattered reads for a median-length motif.
    safe = np.where(idx < 4, idx, 0)          # placeholder base for invalid positions
    invalid = (idx >= 4).astype(np.int32)
    best: dict[str, float] = {}
    for L, entries in by_len.items():
        n = idx.size - L + 1
        if n <= 0:
            continue
        # Number of non-ACGT bases inside each window; non-zero windows are invalid.
        cum = np.concatenate(([0], np.cumsum(invalid)))
        bad = cum[L:] - cum[:-L]
        valid = bad == 0
        if not valid.any():
            continue
        for name, mat, max_possible in entries:
            if max_possible <= 0:
                best[name] = max(best.get(name, 0.0), 0.0)
                continue
            total = np.zeros(n, dtype=np.float64)
            for j in range(L):
                total += mat[j][safe[j:j + n]]
            sc = total[valid].max()
            frac = float(sc) / max_possible
            if name not in best or frac > best[name]:
                best[name] = frac
    for name in motifs:
        best.setdefault(name, float("-inf"))
    return best


def hit_matrix(sequences: dict[str, str], motifs: dict[str, np.ndarray],
               threshold: float = DEFAULT_THRESHOLD) -> tuple[np.ndarray, list, list]:
    """Boolean (sequence x motif) matrix of threshold-clearing best scores.

    Returned with its row and column labels in sorted order so that output
    ordering is deterministic regardless of dict insertion order.
    """
    seq_names = sorted(sequences)
    motif_names = sorted(motifs)
    out = np.zeros((len(seq_names), len(motif_names)), dtype=bool)
    for i, s in enumerate(seq_names):
        fr = max_score_fractions(sequences[s], motifs)
        for j, m in enumerate(motif_names):
            out[i, j] = fr[m] >= threshold
    return out, seq_names, motif_names


def score_matrix(sequences: dict[str, str], motifs: dict[str, np.ndarray],
                 ) -> tuple[np.ndarray, list, list]:
    """Continuous (sequence x motif) matrix of best score fractions."""
    seq_names = sorted(sequences)
    motif_names = sorted(motifs)
    out = np.zeros((len(seq_names), len(motif_names)), dtype=float)
    for i, s in enumerate(seq_names):
        fr = max_score_fractions(sequences[s], motifs)
        for j, m in enumerate(motif_names):
            out[i, j] = fr[m]
    return out, seq_names, motif_names


# --------------------------------------------------------------------------- #
# Sequence backgrounds
# --------------------------------------------------------------------------- #
def shuffle_mononucleotide(seq: str, rng: np.random.Generator) -> str:
    """Permute bases. Preserves length and exact base composition."""
    a = np.frombuffer(seq.encode("ascii"), dtype=np.uint8).copy()
    rng.shuffle(a)
    return a.tobytes().decode("ascii")


def shuffle_dinucleotide(seq: str, rng: np.random.Generator) -> str:
    """Altschul-Erikson dinucleotide-preserving shuffle.

    Preserves length, base composition **and** dinucleotide frequencies, which
    matters here because PWM match rates are sensitive to local composition
    (CpG especially). Implemented as a uniformly random Eulerian walk on the
    dinucleotide graph: shuffle each vertex's out-edges, then repair
    connectivity by re-rooting each component's last edge toward the final
    vertex, which is the standard construction.

    Falls back to a mononucleotide shuffle for sequences shorter than 4 bases,
    where the construction is degenerate.
    """
    s = seq.upper()
    if len(s) < 4:
        return shuffle_mononucleotide(s, rng)

    last = s[-1]
    edges: dict[str, list[str]] = {}
    for a, b in zip(s, s[1:]):
        edges.setdefault(a, []).append(b)

    # Connectivity repair: for each vertex, the edge chosen last must lead,
    # eventually, to `last`. Build a spanning tree toward `last` first.
    verts = list(edges)
    last_edge: dict[str, str] = {}
    for v in verts:
        if v == last:
            continue
        # pick, among this vertex's out-edges, one that reaches `last`
        choices = list(dict.fromkeys(edges[v]))
        rng.shuffle(choices)
        picked = None
        for c in choices:
            # walk the tentative tree to see whether c reaches `last`
            seen, cur = set(), c
            while cur is not None and cur not in seen:
                if cur == last:
                    picked = c
                    break
                seen.add(cur)
                cur = last_edge.get(cur)
            if picked is not None:
                break
        last_edge[v] = picked if picked is not None else choices[0]

    # Shuffle the remaining out-edges and append the reserved last edge.
    order: dict[str, list[str]] = {}
    for v in verts:
        rest = list(edges[v])
        if v in last_edge:
            rest.remove(last_edge[v])
        rng.shuffle(rest)
        order[v] = rest + ([last_edge[v]] if v in last_edge else [])

    out = [s[0]]
    cur = s[0]
    pos = {v: 0 for v in verts}
    for _ in range(len(s) - 1):
        lst = order.get(cur)
        if not lst or pos[cur] >= len(lst):
            # Degenerate walk (can happen on pathological inputs): fall back
            # rather than emit a truncated sequence.
            return shuffle_mononucleotide(s, rng)
        nxt = lst[pos[cur]]
        pos[cur] += 1
        out.append(nxt)
        cur = nxt
    return "".join(out)


def gc_fraction(seq: str) -> float:
    s = seq.upper()
    n = sum(s.count(b) for b in "ACGT")
    return (s.count("G") + s.count("C")) / n if n else float("nan")


def stable_seed(name: str) -> int:
    """A process-independent 32-bit seed component for a sequence name.

    Python's built-in `hash()` is salted per process (PYTHONHASHSEED), so using
    it here would make the shuffle ensemble differ between runs while every
    docstring and test claimed it was reproducible. It did: two runs of the same
    analysis returned 43 and 46 significant motifs. A fixed digest removes that.
    """
    return int.from_bytes(hashlib.sha256(name.encode("utf-8")).digest()[:4], "big")


def build_background(sequences: dict[str, str], n_replicates: int, seed: int,
                     kind: str = "dinucleotide") -> dict[str, list[str]]:
    """`n_replicates` shuffled copies of each sequence, deterministically seeded.

    The seed is derived per (sequence, replicate) from one master seed, so the
    ensemble is reproducible and independent of iteration order.
    """
    if kind not in ("dinucleotide", "mononucleotide"):
        raise ValueError(f"unknown background kind: {kind}")
    fn = shuffle_dinucleotide if kind == "dinucleotide" else shuffle_mononucleotide
    out: dict[str, list[str]] = {}
    for name in sorted(sequences):
        reps = []
        for r in range(n_replicates):
            rng = np.random.default_rng([seed, stable_seed(name), r])
            reps.append(fn(sequences[name], rng))
        out[name] = reps
    return out


# --------------------------------------------------------------------------- #
# Motif metadata
# --------------------------------------------------------------------------- #
_HOCOMOCO_NAME = re.compile(r"^([A-Z0-9]+)_(HUMAN|MOUSE)\.H11MO\.(\d+)\.([A-E])$")


def motif_metadata(motif_names) -> list[dict]:
    """Split a HOCOMOCO v11 model id into TF, model index and quality class.

    `NR1H4_HUMAN.H11MO.1.B` -> TF NR1H4, model 1, quality B. The quality letter
    is HOCOMOCO's own confidence grade (A best, D/E worst) and is reported
    because the original analysis ignored it entirely: four of the five motifs
    the manuscript names are class B or C.
    """
    rows = []
    for name in sorted(motif_names):
        m = _HOCOMOCO_NAME.match(name)
        if m:
            tf, species, model, quality = m.groups()
        else:
            tf, species, model, quality = name.split("_")[0], "", "", ""
        rows.append({"motif": name, "tf": tf, "species": species,
                     "model_index": model, "hocomoco_quality": quality,
                     "motif_length": None})
    return rows
