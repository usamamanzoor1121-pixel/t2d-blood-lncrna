#!/usr/bin/env python3
"""
meta_core.py — cross-cohort synthesis statistics for Stage 6.

Every function here is pure and takes per-cohort estimates as plain arrays, so
each can be checked against a hand-computable case (tests/test_stage6_meta.py).

WHAT IS DELIBERATELY SEPARATE. Effect-size synthesis (how large is the effect,
with what uncertainty) and directional replication (did independent cohorts
agree in sign) answer different questions and are returned as different columns.
They are never folded into one composite score. The manuscript's original
criterion multiplied a sample-size-weighted log2FC by (2 x concordance - 1),
which both conflates them and - because 3-of-3 agreement scores the maximum
multiplier of 1.0 while occurring 25% of the time by chance - rewards exactly
the low-coverage genes that identifier fractures created.

SAMPLE-SIZE WEIGHTING IS NOT REPLICATION EVIDENCE. Stouffer's weighted-Z lets
one large cohort dominate: a gene can reach a small combined p from a single
study. It is computed here only to reproduce the original manuscript's method
for comparison, and is labelled as such wherever it is reported.
"""
from __future__ import annotations

import numpy as np
from scipy import stats

#: Random-effects tau^2 is poorly estimated from few studies. Below this many
#: cohorts the DL estimate is reported but flagged unstable, and the
#: fixed-effect estimate is reported beside it. Not tuned: 5 is the threshold
#: fixed in docs/stage6_design.md before results existed.
MIN_K_RANDOM_EFFECTS = 5


# --------------------------------------------------------------------------
# standard errors derived from committed test statistics
# --------------------------------------------------------------------------
def se_from_stat(log2fc: np.ndarray, stat: np.ndarray, method: str) -> np.ndarray:
    """Exact SE of log2FC, derived from the test statistic Stage 2 committed.

    This is a rearrangement, not an approximation: each statistic is by
    definition the estimate divided by its own standard error.

      DESeq2        stat = Wald z = beta / SE          -> SE = beta / z
      limma_voom    stat = moderated t = beta / SE     -> SE = beta / t
      limma_trend   same
      welch_t       stat = t = beta / SE               -> SE = beta / t
      edgeR         stat = F on 1 numerator df, |t| = sqrt(F)
                                                       -> SE = |beta| / sqrt(F)

    Returns NaN where the statistic is zero or non-finite; callers must count
    those exclusions rather than silently dropping them.
    """
    log2fc = np.asarray(log2fc, dtype=float)
    stat = np.asarray(stat, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        if method == "edgeR":
            se = np.abs(log2fc) / np.sqrt(stat)
        else:
            se = np.abs(log2fc / stat)
    se = np.where(np.isfinite(se) & (se > 0), se, np.nan)
    return se


# --------------------------------------------------------------------------
# effect-size synthesis
# --------------------------------------------------------------------------
def fixed_effect(beta: np.ndarray, se: np.ndarray) -> dict:
    """Inverse-variance fixed-effect pooling.

    Assumes every cohort estimates one common true effect; between-cohort
    variation is treated as sampling error alone. With heterogeneous cohorts
    that assumption is strong, which is why Q/I^2 are always reported beside it.
    """
    beta = np.asarray(beta, float)
    se = np.asarray(se, float)
    ok = np.isfinite(beta) & np.isfinite(se) & (se > 0)
    k = int(ok.sum())
    if k == 0:
        return dict(k=0, beta=np.nan, se=np.nan, ci_low=np.nan, ci_high=np.nan,
                    z=np.nan, p=np.nan)
    w = 1.0 / se[ok] ** 2
    b = float((w * beta[ok]).sum() / w.sum())
    s = float(np.sqrt(1.0 / w.sum()))
    z = b / s
    return dict(k=k, beta=b, se=s, ci_low=b - 1.96 * s, ci_high=b + 1.96 * s,
                z=float(z), p=float(2 * stats.norm.sf(abs(z))))


def heterogeneity(beta: np.ndarray, se: np.ndarray) -> dict:
    """Cochran's Q, its p-value, I^2 and the DerSimonian-Laird tau^2."""
    beta = np.asarray(beta, float)
    se = np.asarray(se, float)
    ok = np.isfinite(beta) & np.isfinite(se) & (se > 0)
    k = int(ok.sum())
    if k < 2:
        return dict(k=k, Q=np.nan, Q_p=np.nan, I2=np.nan, tau2=np.nan)
    w = 1.0 / se[ok] ** 2
    b_fe = (w * beta[ok]).sum() / w.sum()
    Q = float((w * (beta[ok] - b_fe) ** 2).sum())
    df = k - 1
    Q_p = float(stats.chi2.sf(Q, df))
    I2 = float(max(0.0, (Q - df) / Q) * 100) if Q > 0 else 0.0
    C = w.sum() - (w ** 2).sum() / w.sum()
    tau2 = float(max(0.0, (Q - df) / C)) if C > 0 else 0.0
    return dict(k=k, Q=Q, Q_p=Q_p, I2=I2, tau2=tau2)


def random_effects(beta: np.ndarray, se: np.ndarray) -> dict:
    """DerSimonian-Laird random-effects pooling.

    `unstable` is True when fewer than MIN_K_RANDOM_EFFECTS cohorts contribute;
    the estimate is still returned, because suppressing it would hide the
    instability rather than disclose it.
    """
    het = heterogeneity(beta, se)
    beta = np.asarray(beta, float)
    se = np.asarray(se, float)
    ok = np.isfinite(beta) & np.isfinite(se) & (se > 0)
    k = int(ok.sum())
    if k == 0:
        return dict(k=0, beta=np.nan, se=np.nan, ci_low=np.nan, ci_high=np.nan,
                    z=np.nan, p=np.nan, tau2=np.nan, unstable=True)
    tau2 = het["tau2"] if np.isfinite(het["tau2"]) else 0.0
    w = 1.0 / (se[ok] ** 2 + tau2)
    b = float((w * beta[ok]).sum() / w.sum())
    s = float(np.sqrt(1.0 / w.sum()))
    z = b / s
    return dict(k=k, beta=b, se=s, ci_low=b - 1.96 * s, ci_high=b + 1.96 * s,
                z=float(z), p=float(2 * stats.norm.sf(abs(z))), tau2=tau2,
                unstable=bool(k < MIN_K_RANDOM_EFFECTS))


# --------------------------------------------------------------------------
# the original manuscript's method, reproduced for comparison
# --------------------------------------------------------------------------
def stouffer_weighted_z(pvalue: np.ndarray, stat_sign: np.ndarray,
                        n_total: np.ndarray) -> dict:
    """Stouffer's inverse-normal combination, weighted by sqrt(n).

    Reproduces 02_meta_analysis_deg.py exactly, including its two-sided
    z = Phi^-1(1 - p/2) * sign(t) construction. Reported for comparison with the
    original manuscript, NOT as evidence of independent replication.

    `stat_sign` MUST be a signed quantity - pass log2FC, or a signed statistic.
    Passing an unsigned statistic makes every cohort appear to agree and
    inflates the combined z; edgeR's glmQLFTest reports F, which is always
    positive, so it is never a valid direction (see run_meta_analysis.py).
    """
    p = np.asarray(pvalue, float)
    sgn = np.asarray(stat_sign, float)
    n = np.asarray(n_total, float)
    ok = np.isfinite(p) & np.isfinite(sgn) & np.isfinite(n) & (p > 0) & (p <= 1)
    k = int(ok.sum())
    if k == 0:
        return dict(k=0, z=np.nan, p=np.nan)
    w = np.sqrt(n[ok])
    z = stats.norm.isf(p[ok] / 2) * np.sign(sgn[ok])
    z_meta = float((w * z).sum() / np.sqrt((w ** 2).sum()))
    return dict(k=k, z=z_meta, p=float(2 * stats.norm.sf(abs(z_meta))))


def published_effect_score(log2fc: np.ndarray, n_total: np.ndarray) -> dict:
    """The manuscript's concordance-discounted effect score.

    weighted_log2FC x (2 * concordance - 1), where concordance is the larger of
    the positive and negative sign fractions. Reproduced so the revised
    framework can be compared against it, and because its failure mode is part
    of the finding: at k = 3, perfect agreement gives the maximum multiplier of
    1.0 while occurring by chance 25% of the time.
    """
    b = np.asarray(log2fc, float)
    n = np.asarray(n_total, float)
    ok = np.isfinite(b) & np.isfinite(n)
    if not ok.any():
        return dict(concordance=np.nan, weighted_log2FC=np.nan,
                    effect_score=np.nan, multiplier=np.nan)
    w = np.sqrt(n[ok])
    sgn = np.sign(b[ok])
    conc = float(max((sgn > 0).mean(), (sgn < 0).mean()))
    wl = float((w * b[ok]).sum() / w.sum())
    mult = 2 * conc - 1
    return dict(concordance=conc, weighted_log2FC=wl,
                effect_score=wl * mult, multiplier=mult)


# --------------------------------------------------------------------------
# directional replication
# --------------------------------------------------------------------------
def directional_concordance(log2fc: np.ndarray) -> dict:
    """Sign agreement across cohorts, with the correct exact binomial null.

    Two nulls are returned because they answer different questions and the
    difference matters at the small k these data provide:

      p_posthoc      direction chosen AFTER seeing the data - which is what a
                     "fraction agreeing" criterion does. P(all k agree) under
                     random signs = 2 * 0.5^k. At k=3 this is 0.25.
      p_prespecified direction fixed in advance. P = 0.5^k. At k=3, 0.125.

    Zero effects are counted and excluded from the sign test rather than
    assigned a direction.
    """
    b = np.asarray(log2fc, float)
    ok = np.isfinite(b)
    k = int(ok.sum())
    n_pos = int((b[ok] > 0).sum())
    n_neg = int((b[ok] < 0).sum())
    n_zero = int((b[ok] == 0).sum())
    k_signed = n_pos + n_neg
    if k_signed == 0:
        return dict(k=k, n_pos=n_pos, n_neg=n_neg, n_zero=n_zero,
                    concordance=np.nan, major_direction=0,
                    p_posthoc=np.nan, p_prespecified=np.nan)
    n_major = max(n_pos, n_neg)
    conc = n_major / k_signed
    # Post-hoc: probability of at least this much agreement in EITHER direction.
    p_post = float(min(1.0, 2 * stats.binom.sf(n_major - 1, k_signed, 0.5)))
    # Prespecified: one direction only.
    p_pre = float(stats.binom.sf(n_major - 1, k_signed, 0.5))
    return dict(k=k_signed, n_pos=n_pos, n_neg=n_neg, n_zero=n_zero,
                concordance=float(conc),
                major_direction=1 if n_pos >= n_neg else -1,
                p_posthoc=p_post, p_prespecified=p_pre)


def binomial_replication_weight(log2fc: np.ndarray) -> float:
    """Replication credit that cannot saturate at low coverage.

    weight = 1 - p_posthoc, so 3-of-3 (p = 0.25) scores 0.75 while 8-of-8
    (p = 0.0078) scores 0.992, in place of the published criterion which gives
    both the maximum 1.0.

    THIS IS NOT PROMOTED TO THE PRIMARY ANALYSIS. It is one of four criterion
    variants reported in Stage 6; benchmarking it is Stage 7's job (review item
    13). An unbenchmarked criterion is a sensitivity analysis, not a method.
    """
    d = directional_concordance(log2fc)
    if not np.isfinite(d["p_posthoc"]):
        return float("nan")
    return float(1.0 - d["p_posthoc"])


# --------------------------------------------------------------------------
# multiple testing
# --------------------------------------------------------------------------
def benjamini_hochberg(p: np.ndarray) -> np.ndarray:
    """BH step-up adjusted p-values. NaNs pass through and do not enter n."""
    p = np.asarray(p, float)
    out = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    n = int(ok.sum())
    if n == 0:
        return out
    idx = np.where(ok)[0]
    order = idx[np.argsort(p[idx], kind="mergesort")]
    ranked = p[order] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    out[order] = np.minimum(adj, 1.0)
    return out


def jaccard(a: set, b: set) -> float:
    u = len(a | b)
    return float(len(a & b) / u) if u else float("nan")


def hypergeometric_overlap(a: set, b: set, universe: set) -> dict:
    """P(overlap >= observed) for two gene sets drawn from a shared universe."""
    a = a & universe
    b = b & universe
    N, K, n = len(universe), len(a), len(b)
    obs = len(a & b)
    if N == 0 or K == 0 or n == 0:
        return dict(overlap=obs, expected=np.nan, p=np.nan, jaccard=np.nan)
    expected = K * n / N
    p = float(stats.hypergeom.sf(obs - 1, N, K, n))
    return dict(overlap=obs, expected=float(expected), p=p,
                jaccard=jaccard(a, b))
