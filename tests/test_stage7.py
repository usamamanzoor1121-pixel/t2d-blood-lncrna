#!/usr/bin/env python3
"""
test_stage7.py — validation for the Stage 7 framework.

Covers the ten areas the Stage 7 brief requires. Every statistical assertion
uses a case whose answer is known by hand or by construction, so the test
checks the implementation rather than restating it.

Run:  python3 tests/test_stage7.py
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "meta_analysis"))
sys.path.insert(0, str(ROOT / "scripts" / "stage7"))

from meta_core import (benjamini_hochberg, binomial_replication_weight,  # noqa: E402
                       directional_concordance, se_from_stat)
import leave_one_out as loo  # noqa: E402
import simulate_criteria as sim  # noqa: E402

failures: list[str] = []


def check(cond: bool, msg: str) -> None:
    print(f"  [{'PASS' if cond else 'FAIL'}] {msg}")
    if not cond:
        failures.append(msg)


def close(a, b, tol=1e-9):
    return bool(np.isfinite(a) and np.isfinite(b) and abs(a - b) <= tol)


# ===========================================================================
print("\n1. Simulation reproducibility")
# ===========================================================================
struct = sim.Structure()
r1 = sim.run_scenario(struct, "B_shared_effect", 0.5, 200, 3, 42, "T")
r2 = sim.run_scenario(struct, "B_shared_effect", 0.5, 200, 3, 42, "T")
check(all(a["tp"] == b["tp"] and a["fp"] == b["fp"] for a, b in zip(r1, r2)),
      "the same seed reproduces identical counts, replicate for replicate")
r3 = sim.run_scenario(struct, "B_shared_effect", 0.5, 200, 3, 43, "T")
check(any(a["tp"] != c["tp"] for a, c in zip(r1, r3)),
      "a different seed gives different draws (the seed is actually used)")

rngA = np.random.default_rng([sim.MASTER_SEED, 7, 0])
rngB = np.random.default_rng([sim.MASTER_SEED, 7, 0])
mA = struct.draw(rngA, 100)[0]
mB = struct.draw(rngB, 100)[0]
check(np.array_equal(mA, mB), "coverage masks are reproducible from the seed")
check(mA.shape[1] == 7, "the simulator uses all 7 whole-blood cohorts")

# ===========================================================================
print("\n2. Null false-positive calibration")
# ===========================================================================
# Under a complete null with alpha = 0.05 and BH, the expected proportion of
# true nulls rejected must be far below alpha; BH controls FDR, and with no
# true effects every rejection is a false one.
rows = sim.run_scenario(struct, "A_complete_null", 0.0, 1000, 20, 11, "A")
import pandas as pd  # noqa: E402
d = pd.DataFrame(rows)
for crit in ["V1_V2_stouffer_global", "FE_global", "V3_stouffer_stratum"]:
    s = d[d.criterion.eq(crit)]
    check(float(s.fpr.mean()) < 0.01,
          f"{crit}: null false-positive rate {float(s.fpr.mean()):.5f} is well "
          f"under 1%")
    check(float(s.tp.sum()) == 0,
          f"{crit}: no true positives exist under the complete null")

# ===========================================================================
print("\n3. Directional concordance and the binomial weight")
# ===========================================================================
d3 = directional_concordance(np.array([1.0, 2.0, 3.0]))
check(close(d3["p_posthoc"], 0.25),
      "3 of 3 agreement has post-hoc probability exactly 0.25")
check(close(binomial_replication_weight(np.ones(3)), 0.75)
      and close(binomial_replication_weight(np.ones(7)), 1 - 2 * 0.5 ** 7),
      "binomial weight rises with coverage: 0.75 at k=3, 0.984 at k=7")
# The structural consequence the benchmark exists to expose.
check(directional_concordance(np.ones(3))["p_posthoc"] > sim.ALPHA,
      "a 3-cohort gene can NEVER pass a concordance gate at alpha=0.05 - its "
      "best attainable p is 0.25")
check(directional_concordance(np.ones(5))["p_posthoc"] > sim.ALPHA,
      "nor can a 5-cohort gene: 5 of 5 gives p = 0.0625, still above 0.05")
check(close(directional_concordance(np.ones(6))["p_posthoc"], 2 * 0.5 ** 6)
      and 2 * 0.5 ** 6 < sim.ALPHA,
      "6 of 6 (p = 0.03125) is the SMALLEST coverage a concordance gate can "
      "ever pass - so such a gate is blind below 6 cohorts, where 745 of the "
      "984 evaluable lncRNAs (75.7%) sit")

# ===========================================================================
print("\n4. Meta-analysis recalculation, against a hand-computed case")
# ===========================================================================
# Two cohorts, beta 1.0 and 2.0, SE 1.0 each -> pooled 1.5, SE sqrt(0.5).
B = np.array([[1.0, 2.0, np.nan]])
S = np.array([[1.0, 1.0, np.nan]])
N = np.array([100.0, 100.0, 100.0])
r = loo.synthesise_matrix(B, S, N)
check(close(float(r["fe_log2FC"][0]), 1.5)
      and close(float(r["fe_se"][0]), math.sqrt(0.5)),
      "vectorised fixed effect reproduces the hand-computed 1.5 +/- sqrt(0.5)")
check(int(r["k"][0]) == 2, "a NaN cohort is excluded from k, not counted")
check(close(float(r["het_I2"][0]), 0.0),
      "I2 = 0 for two mutually compatible estimates")
# Unequal precision: beta 0 (SE 1) and 3 (SE 0.5) -> weights 1 and 4 -> 2.4
r2 = loo.synthesise_matrix(np.array([[0.0, 3.0]]), np.array([[1.0, 0.5]]),
                           np.array([10.0, 10.0]))
check(close(float(r2["fe_log2FC"][0]), 2.4),
      "inverse-variance weighting favours the more precise cohort")

# ===========================================================================
print("\n5. Cohort removal behaves as intended")
# ===========================================================================
B3 = np.array([[1.0, 1.0, 1.0]])
S3 = np.array([[1.0, 1.0, 1.0]])
full = loo.synthesise_matrix(B3, S3, np.array([10.0, 10.0, 10.0]))
drop = loo.synthesise_matrix(B3[:, :2], S3[:, :2], np.array([10.0, 10.0]))
check(int(full["k"][0]) == 3 and int(drop["k"][0]) == 2,
      "removing a cohort reduces the contributing count by exactly one")
check(float(drop["fe_se"][0]) > float(full["fe_se"][0]),
      "removing a cohort widens the standard error")
check(close(float(drop["fe_log2FC"][0]), float(full["fe_log2FC"][0])),
      "removing an identical cohort leaves the pooled estimate unchanged")
# A dominant cohort: its removal must move the estimate.
Bd = np.array([[0.0, 0.0, 3.0]])
Sd = np.array([[1.0, 1.0, 0.1]])
fd = loo.synthesise_matrix(Bd, Sd, np.array([10.0, 10.0, 10.0]))
dd = loo.synthesise_matrix(Bd[:, :2], Sd[:, :2], np.array([10.0, 10.0]))
check(abs(float(fd["fe_log2FC"][0]) - float(dd["fe_log2FC"][0])) > 1.0,
      "removing a dominant precise cohort moves the pooled estimate materially")

# ===========================================================================
print("\n6. Coverage-stratified evaluation")
# ===========================================================================
p = np.array([0.001, 0.002, 0.003, 0.004])
k = np.array([3, 3, 7, 7])
st = sim.bh_by_stratum(p, k)
check(close(st[0], 0.002) and close(st[1], 0.002),
      "BH within the 3-cohort stratum uses n=2, not n=4")
check(close(st[2], 0.004) and close(st[3], 0.004),
      "BH within the 7-cohort stratum uses its own n=2")
glob = benjamini_hochberg(p)
check(not close(glob[0], st[0]),
      "stratified and global BH genuinely differ on the same p-values")

# ===========================================================================
print("\n7. Standard errors derived from test statistics")
# ===========================================================================
check(close(float(se_from_stat(np.array([2.0]), np.array([4.0]), "welch_t")[0]), 0.5),
      "SE = |log2FC / t| for a signed statistic")
check(close(float(se_from_stat(np.array([-2.0]), np.array([16.0]), "edgeR")[0]), 0.5),
      "SE = |log2FC| / sqrt(F) for edgeR's 1-df F")

# ===========================================================================
print("\n8. Positive-control eligibility")
# ===========================================================================
import positive_controls as pc  # noqa: E402

allg = [g for c in pc.CONTROLS.values() for g in c["genes"]]
check(len(allg) == len(set(allg)),
      "no gene appears in two different control tiers")
own = {"GABPB1-AS1", "ZBED3", "DIAPH1", "GIMAP7", "ANKRD18A", "LGALS9C",
       "MCTS1", "SNHG19", "BAIAP2-DT"}
check(not (set(allg) & own),
      "this project's OWN candidates are excluded from the control set - "
      "using them would be circular")
check(all(c["evidence"].strip() for c in pc.CONTROLS.values()),
      "every control tier carries a stated evidence source")
check(pc.CONTROLS["PC-G_TXNIP"]["tissue"].startswith("PBMC"),
      "TXNIP's tissue mismatch (PBMC evidence, whole-blood analysis) is recorded")
check("not independently established" in
      pc.CONTROLS["PC-B_neutrophil_granule"]["expected_direction"],
      "the neutrophil set's direction is marked as measured, not assumed")
tiers = {c["tier"] for c in pc.CONTROLS.values()}
check(len(tiers) >= 4, f"the controls span {len(tiers)} distinct tiers")

# ===========================================================================
print("\n9. GSE184050 exclusion and the whole-blood/PBMC split")
# ===========================================================================
check("GSE185011" not in loo.WHOLE_BLOOD,
      "GSE185011 (PBMC) is absent from the whole-blood leave-one-out set")
check(len(loo.WHOLE_BLOOD) == 7, "7 whole-blood cohorts are analysed")
check("GSE184050" in loo.WHOLE_BLOOD,
      "GSE184050 is included (and separately reported), not silently dropped")
rows = [c for c in loo.WHOLE_BLOOD]
check(len(set(rows)) == len(rows), "no cohort is listed twice")

# ===========================================================================
print("\n10. Stability thresholds match the pre-registered design")
# ===========================================================================
check(close(loo.EFFECT_TOLERANCE, 0.25),
      "the effect tolerance is the +/-25% fixed in docs/stage7_design.md 3.2")
check(loo.MIN_LOO_SIGNIFICANT == 5,
      "moderate stability requires 5 of 7, as fixed in the design document")
check(loo.MIN_COHORTS == 3,
      "the 3-cohort minimum matches Stage 6")

# ===========================================================================
print("\n11. Stage 7 outputs regenerate from committed Stage 6 inputs")
# ===========================================================================
import csv  # noqa: E402

agree = ROOT / "results/revised/stage7/loo_agreement_with_stage6.csv"
if agree.exists():
    rows = list(csv.DictReader(open(agree)))
    worst = max(float(r["max_rel_diff_log2FC"]) for r in rows)
    check(worst <= 1e-5,
          f"the vectorised synthesis reproduces committed Stage 6 to a relative "
          f"{worst:.2g} (6-significant-figure storage bound)")
    check(len(rows) >= 7, f"{len(rows)} method x model combinations were checked")
else:
    print("  [SKIP] leave_one_out.py has not been run yet")

cls_path = ROOT / "results/revised/stage7/stability_classification.csv.gz"
if cls_path.exists():
    c = pd.read_csv(cls_path)
    bad = c[(c.stability_class == "highly stable")
            & (c.n_loo_analyses < len(loo.WHOLE_BLOOD))]
    check(len(bad) == 0,
          "no gene is called 'highly stable' without being tested in all 7 "
          "leave-one-out analyses")
    bad2 = c[(c.stability_class == "highly stable") & (c.any_sign_change)]
    check(len(bad2) == 0, "no 'highly stable' gene has a sign change")
else:
    print("  [SKIP] stability classification not present yet")

print("\n" + "=" * 74)
if failures:
    print(f"FAILED ({len(failures)}):")
    for f in failures:
        print("  -", f)
    sys.exit(1)
print("All Stage 7 tests passed.")
sys.exit(0)
