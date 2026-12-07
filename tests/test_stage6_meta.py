#!/usr/bin/env python3
"""
test_stage6_meta.py — validation for the Stage 6 meta-analysis framework.

Covers the ten areas required by the Stage 6 brief. Every statistical assertion
uses a case whose answer is known by hand, computed in the docstring or comment
beside it, so the test checks the implementation rather than restating it.

Run:  python3 tests/test_stage6_meta.py
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "meta_analysis"))

from lib.gene_identity import (GeneIdentity, ST_AMBIGUOUS,  # noqa: E402
                               ST_COLLISION, ST_CURRENT, ST_HARMONISED,
                               ST_NOT_GENCODE, ST_UNNAMED, coarse_track)
from meta_core import (benjamini_hochberg, binomial_replication_weight,  # noqa: E402
                       directional_concordance, fixed_effect, heterogeneity,
                       hypergeometric_overlap, jaccard, published_effect_score,
                       random_effects, se_from_stat, stouffer_weighted_z)

failures: list[str] = []


def check(cond: bool, msg: str) -> None:
    print(f"  [{'PASS' if cond else 'FAIL'}] {msg}")
    if not cond:
        failures.append(msg)


def close(a: float, b: float, tol: float = 1e-9) -> bool:
    return bool(np.isfinite(a) and np.isfinite(b) and abs(a - b) <= tol)


# ===========================================================================
print("\n1. Gene-identifier harmonisation and the collision rule")
# ===========================================================================
gi = GeneIdentity(ROOT / "results/revised/annotation")
check(len(gi.harmonise) > 500,
      f"harmonisation map loaded ({len(gi.harmonise)} resolved symbols)")

# A deprecated symbol whose current counterpart is ABSENT is renamed.
r = gi.canonicalise({"H2AFY", "ACTB"})
check(r["H2AFY"].canonical_id == "MACROH2A1" and r["H2AFY"].status == ST_HARMONISED,
      "H2AFY alone -> MACROH2A1 (HGNC prev_symbol)")

# THE REGRESSION CASE. Both vintages measured in one cohort: two features, and
# merging them would alter measured values. This is the defect that forced two
# Stage 5 re-runs.
r = gi.canonicalise({"H2AFY", "MACROH2A1", "ACTB"})
check(r["H2AFY"].canonical_id == "H2AFY" and r["H2AFY"].status == ST_COLLISION,
      "H2AFY + MACROH2A1 co-present -> NOT merged, deprecated name kept")
check(r["MACROH2A1"].canonical_id == "MACROH2A1",
      "the current symbol keeps its own identity in a collision")
check(len({v.canonical_id for v in r.values()}) == 3,
      "a collision produces no duplicate canonical id and loses no gene")

# TTLL11-IT1 is an intronic transcript, not its host gene. The HGNC record
# routes it to TTLL11; where both are measured the rename must be blocked.
r = gi.canonicalise({"TTLL11-IT1", "TTLL11"})
check(r["TTLL11-IT1"].canonical_id == "TTLL11-IT1" and r["TTLL11-IT1"].status == ST_COLLISION,
      "TTLL11-IT1 is never folded into its host gene TTLL11")
r = gi.canonicalise({"USP12-AS2", "USP12-AS1"})
check(r["USP12-AS2"].canonical_id == "USP12-AS2",
      "USP12-AS2 is never merged with USP12-AS1 (distinct antisense RNAs)")
r = gi.canonicalise({"BRWD1-IT2", "BRWD1-AS1"})
check(r["BRWD1-IT2"].canonical_id == "BRWD1-IT2",
      "BRWD1-IT2 is never merged with BRWD1-AS1")

# One-to-many mappings are never guessed.
r = gi.canonicalise({"QARS"})          # -> EPRS1 or QARS1
check(r["QARS"].status == ST_AMBIGUOUS and r["QARS"].canonical_id == "QARS",
      "an ambiguous one-to-many symbol is kept, never resolved by guessing")

# Determinism and order-independence.
ids = {"H2AFY", "MACROH2A1", "SARS", "ACTB", "ENSG00000290825"}
a = gi.canonicalise(ids)
b = gi.canonicalise(list(ids)[::-1])
check(all(a[k].canonical_id == b[k].canonical_id for k in ids),
      "canonicalisation is deterministic and independent of input order")

# ===========================================================================
print("\n2. Duplicate-gene prevention and biotype assignment")
# ===========================================================================
r = gi.canonicalise({"SARS", "H2AFY", "ACTB", "TTLL11-IT1"})
check(len({v.canonical_id for v in r.values()}) == len(r),
      "no two analysed identifiers collapse onto one canonical gene here")
check(r["ACTB"].coarse_class == "protein_coding",
      f"ACTB is annotated protein_coding (got {r['ACTB'].coarse_class})")
r2 = gi.canonicalise({"__NOT_A_REAL_GENE__"})
check(r2["__NOT_A_REAL_GENE__"].status == ST_NOT_GENCODE
      and r2["__NOT_A_REAL_GENE__"].coarse_class == "unannotated",
      "a symbol absent from GENCODE v44 is kept, flagged, and left unannotated")
check(coarse_track("lncRNA") == "lncRNA"
      and coarse_track("lncRNA|protein_coding") == "other",
      "an ambiguous multi-class biotype is NOT forced into the lncRNA track")

# ===========================================================================
print("\n3. Standard errors derived from committed test statistics")
# ===========================================================================
# stat is by definition estimate/SE, so SE = |beta/stat|: beta=2, z=4 -> 0.5.
check(close(float(se_from_stat(np.array([2.0]), np.array([4.0]), "DESeq2")[0]), 0.5),
      "DESeq2 Wald z: SE = |log2FC / z| = 0.5")
check(close(float(se_from_stat(np.array([-1.5]), np.array([-3.0]), "welch_t")[0]), 0.5),
      "Welch t: sign of the statistic does not change the SE")
# edgeR glmQLFTest reports F on 1 numerator df, so |t| = sqrt(F): F=16 -> |t|=4.
check(close(float(se_from_stat(np.array([-2.0]), np.array([16.0]), "edgeR")[0]), 0.5),
      "edgeR F on 1 df: SE = |log2FC| / sqrt(F) = 0.5")
check(not np.isfinite(se_from_stat(np.array([1.0]), np.array([0.0]), "DESeq2")[0]),
      "a zero statistic yields no SE rather than an infinite one")

# ===========================================================================
print("\n4. Effect-size synthesis")
# ===========================================================================
# Two cohorts, beta 1.0 and 2.0, both SE 1.0. Equal weights, so the pooled
# estimate is 1.5 with SE sqrt(1/2) = 0.70711 and z = 2.12132.
fe = fixed_effect(np.array([1.0, 2.0]), np.array([1.0, 1.0]))
check(close(fe["beta"], 1.5) and close(fe["se"], math.sqrt(0.5)),
      "fixed effect: equal weights give the mean, SE = sqrt(1/sum w)")
check(close(fe["z"], 1.5 / math.sqrt(0.5), 1e-12),
      "fixed-effect z = pooled beta / pooled SE")
check(close(fe["ci_low"], 1.5 - 1.96 * math.sqrt(0.5))
      and close(fe["ci_high"], 1.5 + 1.96 * math.sqrt(0.5)),
      "95% CI is the pooled estimate +/- 1.96 SE")
# Unequal precision: beta 0 (SE 1) and 3 (SE 0.5) -> weights 1 and 4,
# pooled = (0*1 + 3*4)/5 = 2.4.
fe2 = fixed_effect(np.array([0.0, 3.0]), np.array([1.0, 0.5]))
check(close(fe2["beta"], 2.4), "inverse-variance weighting favours the precise cohort")

# Cochran's Q for the first case: w=1 each, Q = (1-1.5)^2 + (2-1.5)^2 = 0.5,
# df = 1, so I^2 = max(0, (0.5-1)/0.5) = 0.
het = heterogeneity(np.array([1.0, 2.0]), np.array([1.0, 1.0]))
check(close(het["Q"], 0.5) and close(het["I2"], 0.0) and close(het["tau2"], 0.0),
      "Cochran Q = 0.5, I^2 = 0, tau^2 = 0 for two compatible estimates")
re = random_effects(np.array([1.0, 2.0]), np.array([1.0, 1.0]))
check(close(re["beta"], fe["beta"]),
      "with tau^2 = 0 the random-effects estimate equals the fixed-effect one")
check(re["unstable"] is True,
      "random effects at k=2 are flagged unstable (k < 5), not silently reported")
re5 = random_effects(np.ones(5), np.ones(5))
check(re5["unstable"] is False, "at k=5 the instability flag clears")

# ===========================================================================
print("\n5. Directional concordance and the exact binomial nulls")
# ===========================================================================
d = directional_concordance(np.array([1.0, 2.0, 3.0]))
# All 3 agree. Direction chosen after the fact: 2 * 0.5^3 = 0.25.
check(d["k"] == 3 and d["n_pos"] == 3 and close(d["concordance"], 1.0),
      "3 of 3 positive: concordance 1.0")
check(close(d["p_posthoc"], 0.25),
      "3/3 agreement has post-hoc probability EXACTLY 0.25 - limited evidence")
check(close(d["p_prespecified"], 0.125),
      "with a prespecified direction the same data give 0.125")
d8 = directional_concordance(np.ones(8))
check(close(d8["p_posthoc"], 2 * 0.5 ** 8),
      "8 of 8 agreement gives 2 * 0.5^8 = 0.0078125")
d3 = directional_concordance(np.array([1.0, 2.0, -3.0]))
check(close(d3["concordance"], 2 / 3) and close(d3["p_posthoc"], 1.0),
      "2 of 3 agreement is not evidence at all (p = 1.0)")
dz = directional_concordance(np.array([1.0, 0.0, -1.0, np.nan]))
check(dz["n_zero"] == 1 and dz["k"] == 2,
      "a zero effect is counted and excluded from the sign test, not given a direction")

# The replication weight must not saturate where the published criterion does.
w3 = binomial_replication_weight(np.ones(3))
w8 = binomial_replication_weight(np.ones(8))
check(close(w3, 0.75) and close(w8, 1 - 2 * 0.5 ** 8) and w8 > w3,
      "binomial weight: 3/3 scores 0.75 while 8/8 scores 0.992")
pub3 = published_effect_score(np.ones(3), np.full(3, 100.0))
pub8 = published_effect_score(np.ones(8), np.full(8, 100.0))
check(close(pub3["multiplier"], 1.0) and close(pub8["multiplier"], 1.0),
      "the PUBLISHED criterion gives 3/3 and 8/8 the same maximum multiplier "
      "of 1.0 - the saturation this stage exists to expose")

# ===========================================================================
print("\n6. The original manuscript's Stouffer implementation")
# ===========================================================================
# Two cohorts, p = 0.05 each, same sign, n = 100 each. The expected value is
# recomputed here from the formula rather than transcribed as a constant: a
# mistyped literal is itself a failure mode, and this keeps the check
# independent of the function under test while staying exact.
from scipy import stats as _st  # noqa: E402
_zi = _st.norm.isf(0.05 / 2)                      # 1.9599639845
_w = math.sqrt(100.0)
_expected = (_w * _zi + _w * _zi) / math.sqrt(_w ** 2 + _w ** 2)   # 2.7718076487
st = stouffer_weighted_z(np.array([0.05, 0.05]), np.array([1.0, 1.0]),
                         np.array([100.0, 100.0]))
check(close(st["z"], _expected, 1e-12),
      f"Stouffer weighted-Z reproduces the independently computed {_expected:.10f}")
check(close(st["p"], 2 * _st.norm.sf(abs(_expected)), 1e-12),
      "the combined p is two-sided from the combined z")
# Sample-size weighting lets one large cohort dominate: p=1e-8 in a 1000-sample
# cohort outvotes two null 10-sample cohorts pointing the other way.
st2 = stouffer_weighted_z(np.array([1e-8, 0.9, 0.9]), np.array([1.0, -1.0, -1.0]),
                          np.array([1000.0, 10.0, 10.0]))
check(st2["z"] > 3,
      "one large cohort can carry the combined z - weighting is not replication")

# REGRESSION. edgeR's glmQLFTest reports F, which is always positive. Feeding an
# unsigned statistic in as the direction makes discordant cohorts look
# concordant and inflates the combined z. This produced 6,634 "significant"
# protein-coding genes for edgeR against 2-33 for every other method before the
# driver was changed to take its direction from log2FC.
p3 = np.array([0.001, 0.001, 0.001])
beta_mixed = np.array([1.0, -1.0, 1.0])
f_unsigned = np.array([12.0, 12.0, 12.0])      # F is positive whatever the sign
n3 = np.full(3, 100.0)
z_signed = stouffer_weighted_z(p3, beta_mixed, n3)["z"]
z_unsigned = stouffer_weighted_z(p3, f_unsigned, n3)["z"]
check(abs(z_signed) < abs(z_unsigned),
      "an unsigned F statistic inflates Stouffer's z versus the true directions")
check(abs(z_signed) < 2.5 and abs(z_unsigned) > 5,
      "the direction must come from log2FC: mixed signs must not combine as agreement")

# ===========================================================================
print("\n7. Missing-cohort handling")
# ===========================================================================
fe_nan = fixed_effect(np.array([1.0, np.nan, 2.0]), np.array([1.0, 1.0, 1.0]))
check(fe_nan["k"] == 2 and close(fe_nan["beta"], 1.5),
      "a missing estimate is excluded and counted, never imputed")
fe_nose = fixed_effect(np.array([1.0, 2.0]), np.array([np.nan, 1.0]))
check(fe_nose["k"] == 1 and close(fe_nose["beta"], 2.0),
      "a cohort without a derivable SE drops out of inverse-variance pooling")
fe_none = fixed_effect(np.array([np.nan]), np.array([np.nan]))
check(fe_none["k"] == 0 and not np.isfinite(fe_none["beta"]),
      "no contributing cohort yields NaN, never a fabricated estimate")
check(directional_concordance(np.array([np.nan, np.nan]))["k"] == 0,
      "concordance over no finite effects reports k = 0")

# ===========================================================================
print("\n8. Multiple-testing correction")
# ===========================================================================
# p = 0.01..0.05 with n = 5: every BH-adjusted value is exactly 0.05.
adj = benjamini_hochberg(np.array([0.01, 0.02, 0.03, 0.04, 0.05]))
check(np.allclose(adj, 0.05), "BH on 0.01..0.05 (n=5) gives 0.05 throughout")
# Monotonicity enforcement: raw 0.04 at rank 2 of 4 would give 0.08, but the
# step-up rule caps it at the rank-3 value.
adj2 = benjamini_hochberg(np.array([0.001, 0.04, 0.045, 0.05]))
check(np.all(np.diff(adj2) >= -1e-12), "BH output is monotone in the raw p order")
check(close(adj2[0], 0.004), "the smallest p is adjusted by the full family size")
adj3 = benjamini_hochberg(np.array([0.01, np.nan, 0.02]))
check(not np.isfinite(adj3[1]) and close(adj3[0], 0.02) and close(adj3[2], 0.02),
      "NaN p-values pass through and do not inflate the family size (n=2 here)")
check(np.all(benjamini_hochberg(np.array([0.9, 0.95])) <= 1.0),
      "adjusted p-values are capped at 1.0")

# ===========================================================================
print("\n9. Overlap statistics")
# ===========================================================================
check(close(jaccard({1, 2, 3}, {2, 3, 4}), 0.5), "Jaccard of two 3-sets sharing 2 = 0.5")
check(not np.isfinite(jaccard(set(), set())), "Jaccard of two empty sets is undefined, not 0")
h = hypergeometric_overlap(set(range(10)), set(range(5, 15)), set(range(100)))
check(h["overlap"] == 5 and close(h["expected"], 1.0),
      "hypergeometric: 5 shared of 10 and 10 in a universe of 100, expected 1.0")
check(h["p"] < 0.01, "that overlap is significant against the shared universe")

# ===========================================================================
print("\n10. Tissue-stratified cohort eligibility")
# ===========================================================================
import build_meta_inputs as bmi  # noqa: E402

check("GSE185011" not in bmi.WHOLE_BLOOD and "GSE185011" in bmi.PBMC,
      "GSE185011 is PBMC and is absent from the whole-blood primary set")
check(len(bmi.WHOLE_BLOOD) == 7,
      f"the whole-blood primary set has 7 cohorts (got {len(bmi.WHOLE_BLOOD)})")
check("GSE184050" in bmi.TISSUE_AMBIGUOUS,
      "GSE184050's ambiguous 'peripheral blood' tissue field is flagged")
check(not set(bmi.WHOLE_BLOOD) & set(bmi.PBMC),
      "whole-blood and PBMC cohort sets are disjoint - never silently combined")

# ===========================================================================
print("\n11. Cohort coverage, computed from the committed map")
# ===========================================================================
# The committed file is gzipped. An earlier version of this test looked for the
# plain .csv, so section 11 silently skipped on every run; found while running
# the Stage 0-7 regressions for Stage 8 and fixed here (protocol deviation B26).
cov_path = ROOT / "results/revised/meta_analysis/gene_cohort_coverage.csv.gz"
if cov_path.exists():
    import csv
    import gzip
    with gzip.open(cov_path, "rt", encoding="utf-8") as _fh:
        rows = list(csv.DictReader(_fh))
    bad = [r for r in rows
           if int(r["n_whole_blood_cohorts_measured"]) > int(r["n_cohorts_measured"])]
    check(not bad, "whole-blood coverage never exceeds total coverage")
    check(all(int(r["n_whole_blood_cohorts_measured"]) <= 7 for r in rows),
          "no gene is counted in more than 7 whole-blood cohorts")
    ids = [r["canonical_id"] for r in rows]
    check(len(ids) == len(set(ids)),
          "the coverage table has exactly one row per canonical gene")
else:
    print("  [SKIP] coverage table not built yet")

print("\n" + "=" * 74)
if failures:
    print(f"FAILED ({len(failures)}):")
    for f in failures:
        print("  -", f)
    sys.exit(1)
print("All Stage 6 meta-analysis tests passed.")
sys.exit(0)
