#!/usr/bin/env python3
"""
test_stage9.py — validation for the Stage 9 motif framework.

Covers the areas the Stage 9 brief requires. Statistical assertions use cases
whose answer is known by hand or by construction, and the two scanners are
checked against each other so that the fast path used for the backgrounds
cannot silently diverge from the original code path used for Track A.

Run:  python3 tests/test_stage9.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "meta_analysis"))
sys.path.insert(0, str(ROOT / "scripts" / "enrichment"))
sys.path.insert(0, str(ROOT / "scripts" / "motif"))

from meta_core import benjamini_hochberg  # noqa: E402
import gene_sets_stage9 as GS  # noqa: E402
import motif_core as MC  # noqa: E402
import promoter_sequences as PS  # noqa: E402
import redundancy as RD  # noqa: E402

STAGE9 = ROOT / "results" / "revised" / "stage9"
failures: list[str] = []


def check(cond: bool, msg: str) -> None:
    print(f"  [{'PASS' if cond else 'FAIL'}] {msg}")
    if not cond:
        failures.append(msg)


# ===========================================================================
print("\n1. 82 gene-method-model rows vs 60 distinct genes")
# ===========================================================================
sets = GS.build_all_sets()
cls_path = ROOT / "results/revised/stage7/stability_classification.csv.gz"
if cls_path.exists():
    cls = pd.read_csv(cls_path)
    rows = cls[cls.track.eq("protein_coding") & cls.model.eq("unadj")
               & cls.stability_class.eq("moderately stable")]
    check(len(rows) == 82, f"Stage 7's class holds {len(rows)} (gene,method,model) rows")
    check(len(sets["B1_stability_60"]) == 60,
          f"the motif input set is {len(sets['B1_stability_60'])} distinct genes")
    check(len(set(sets["B1_stability_60"])) == len(sets["B1_stability_60"]),
          "no gene appears twice in the input set")
    check(set(sets["B1_stability_60"]) == set(rows.canonical_id),
          "the set is exactly the Stage 7 class, de-duplicated - nothing added "
          "or removed")
    check(len(sets["B2_all_four_methods"]) == 3,
          f"{len(sets['B2_all_four_methods'])} genes are moderately stable under "
          f"all four DE methods")
    check(len(sets["B2b_single_method"]) == 45,
          f"{len(sets['B2b_single_method'])} are moderately stable under exactly one")
    check(set(sets["B2_all_four_methods"]) <= set(sets["B1_stability_60"]),
          "the all-four-methods subset is contained in the 60")
    # The 82 must never be used as a gene count anywhere in Stage 9 outputs.
    inp = STAGE9 / "motif_input_sets.tsv"
    if inp.exists():
        d = pd.read_csv(inp, sep="\t")
        b1 = d[d.set_id.eq("B1_stability_60")]
        check(len(b1) == 1 and int(b1.n_genes.iloc[0]) == 60,
              "the committed input-set table records 60 genes, not 82")
else:
    print("  [SKIP] Stage 7 classification not present")

# ===========================================================================
print("\n2. Removal of CAMP and MMP8")
# ===========================================================================
check(set(GS.PC_B_OVERLAP) == {"CAMP", "MMP8"},
      "the PC-B overlap is exactly CAMP and MMP8")
check(len(sets["B4_granule_9"]) == 9, "the granule set has 9 genes")
check(len(sets["B4b_granule_minus_PCB"]) == 7,
      "removing the two PC-B genes leaves 7")
check(set(sets["B4b_granule_minus_PCB"]) == set(sets["B4_granule_9"]) - {"CAMP", "MMP8"},
      "the reduced set is the granule set minus exactly those two genes")
check(not ({"CAMP", "MMP8"} & set(sets["B4b_granule_minus_PCB"])),
      "neither CAMP nor MMP8 survives into the reduced set")
check(set(sets["B4_granule_9"]) <= set(sets["B1_stability_60"]),
      "the granule set is a subset of the 60")

# ===========================================================================
print("\n3. Protein-coding and lncRNA tracks stay separate")
# ===========================================================================
check("ZBED3" not in sets["C_lncRNA"],
      "ZBED3 is protein-coding and is excluded from the lncRNA track")
check(not (set(sets["C_lncRNA"]) & set(sets["B1_stability_60"])),
      "no gene appears in both the lncRNA track and the protein-coding set")
lnc_path = STAGE9 / "lncrna_motif_descriptive.tsv"
if lnc_path.exists():
    lnc = pd.read_csv(lnc_path, sep="\t")
    check(not lnc.formal_enrichment_tested.any(),
          "no formal enrichment test is run on the lncRNA track")
    check(lnc.why_not_tested.astype(str).str.strip().ne("").all(),
          "every lncRNA row states why it was not formally tested")
enr_path = STAGE9 / "motif_enrichment_results.tsv"
if enr_path.exists():
    enr = pd.read_csv(enr_path, sep="\t")
    check(not enr.set_id.astype(str).str.startswith("C_").any(),
          "the enrichment table contains no lncRNA-track rows")

# ===========================================================================
print("\n4. Promoter window and strand handling")
# ===========================================================================
# Plus strand: window is [TSS-2000, TSS+200] and the TSS is the gene start.
tss, s, e = PS.promoter_window(10000, 20000, 1)
check((tss, s, e) == (10000, 8000, 10200),
      f"plus strand: TSS=gene start, window -2000/+200 -> {s}-{e}")
# Minus strand: TSS is the gene END and the window is mirrored.
tss, s, e = PS.promoter_window(10000, 20000, -1)
check((tss, s, e) == (20000, 19800, 22000),
      f"minus strand: TSS=gene end, window mirrored -> {s}-{e}")
check(PS.promoter_window(100, 200, 1)[1] == 1,
      "a window running off the contig start is clamped to 1, as in the original")
check(e - s + 1 == 2201, "the realised window is 2,201 bp, matching the original run")
# Alternative windows keep the same rule.
_t, s2, e2 = PS.promoter_window(10000, 20000, 1, 500, 500)
check((s2, e2) == (9500, 10500), "a -500/+500 window is applied symmetrically")

# ===========================================================================
print("\n5. The two scanners agree (fast path vs the original code path)")
# ===========================================================================
motifs = MC.parse_meme_original()
check(len(motifs) == 769, f"the original parser reads {len(motifs)} motifs")
fa = ROOT / "data/reference/promoter_GABPB1-AS1.fa"
if fa.exists():
    seq = "".join(fa.read_text().strip().split("\n")[1:]).upper()
    check(len(seq) == 2201, f"the saved original promoter is {len(seq)} bp")
    sample = sorted(motifs)[::40]
    fast = MC.max_score_fractions(seq, motifs)
    worst = max(abs(MC.scan_original(seq, motifs[n])[1] - fast[n]) for n in sample)
    check(worst < 1e-9,
          f"fast scanner matches the original on {len(sample)} motifs "
          f"(max |diff| {worst:.2e})")
    n85 = sum(1 for v in fast.values() if v >= 0.85)
    check(n85 == 76,
          f"{n85} motifs clear 0.85 on this promoter, matching the original run log (76)")
    # Determinism: scanning twice gives identical numbers.
    again = MC.max_score_fractions(seq, motifs)
    check(all(fast[k] == again[k] for k in fast),
          "motif scanning is deterministic across repeat calls")
else:
    print("  [SKIP] original promoter FASTA not present")

# A hand-built case: a sequence containing a motif's exact consensus must
# score 1.0, and its reverse complement must score 1.0 too (both strands).
consensus = np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],
                     dtype=float)                     # A C G T
pad = "TTTTTTTTTT"
check(abs(MC.max_score_fraction(MC.encode(pad + "ACGT" + pad), consensus) - 1.0) < 1e-12,
      "a perfect consensus match scores exactly 1.0")
check(abs(MC.max_score_fraction(MC.encode(pad + "ACGT" + pad), consensus[::-1, ::-1]) - 1.0) < 1e-12,
      "the reverse-complement motif also scores 1.0 (both strands are scanned)")
check(MC.max_score_fraction(MC.encode("N" * 30), consensus) == float("-inf"),
      "a sequence of non-ACGT bases yields no valid window")

# ===========================================================================
print("\n6. Background construction")
# ===========================================================================
rng = np.random.default_rng(7)
test_seq = "".join(rng.choice(list("ACGT"), size=600))


def dinuc_counts(s):
    from collections import Counter
    return Counter(a + b for a, b in zip(s, s[1:]))


sh_di = MC.shuffle_dinucleotide(test_seq, np.random.default_rng(1))
sh_mo = MC.shuffle_mononucleotide(test_seq, np.random.default_rng(1))
check(len(sh_di) == len(test_seq), "dinucleotide shuffle preserves length")
check(sorted(sh_di) == sorted(test_seq),
      "dinucleotide shuffle preserves base composition exactly")
check(dinuc_counts(sh_di) == dinuc_counts(test_seq),
      "dinucleotide shuffle preserves dinucleotide frequencies exactly")
check(abs(MC.gc_fraction(sh_di) - MC.gc_fraction(test_seq)) < 1e-12,
      "GC content is identical by construction, so the background is GC-matched")
check(sh_di != test_seq, "the shuffle actually permutes the sequence")
check(sorted(sh_mo) == sorted(test_seq),
      "mononucleotide shuffle preserves base composition")
# Determinism of the ensemble.
a = MC.build_background({"x": test_seq}, 3, seed=5)["x"]
b = MC.build_background({"x": test_seq}, 3, seed=5)["x"]
check(a == b, "the shuffle ensemble is reproducible from its seed")
check(MC.build_background({"x": test_seq}, 3, seed=6)["x"] != a,
      "a different seed gives a different ensemble")
# Reproducibility ACROSS PROCESSES, not just within one. Python salts hash()
# per process, so an earlier version of the seeding returned 43 significant
# motifs on one run and 46 on the next while claiming to be deterministic.
import subprocess as _sp
_code = (
    "import sys; sys.path.insert(0, %r); import motif_core as MC;"
    "print(MC.stable_seed('CAMP'), MC.build_background({'x': 'ACGTACGTACGTTTGCA'*8},"
    " 2, seed=5)['x'][0])" % str(ROOT / "scripts" / "motif"))
_r1 = _sp.run([sys.executable, "-c", _code], capture_output=True, text=True,
              cwd=str(ROOT), env={**__import__("os").environ, "PYTHONHASHSEED": "1"})
_r2 = _sp.run([sys.executable, "-c", _code], capture_output=True, text=True,
              cwd=str(ROOT), env={**__import__("os").environ, "PYTHONHASHSEED": "999"})
check(_r1.returncode == 0 and _r2.returncode == 0 and
      _r1.stdout.strip() == _r2.stdout.strip() and _r1.stdout.strip() != "",
      "the shuffle ensemble is identical under different PYTHONHASHSEED values "
      "(seeding does not use Python's salted hash)")

# ===========================================================================
print("\n7. Multiple-testing correction")
# ===========================================================================
p = np.array([0.0001, 0.01, 0.02, 0.3, 0.9])
adj = benjamini_hochberg(p)
m = len(p)
manual = np.minimum.accumulate((np.sort(p) * m / np.arange(1, m + 1))[::-1])[::-1]
check(np.allclose(np.sort(adj), manual, atol=1e-12),
      "BH matches a hand-computed step-up adjustment")
try:
    from statsmodels.stats.multitest import multipletests
    check(np.allclose(adj, multipletests(p, method="fdr_bh")[1], atol=1e-12),
          "BH matches statsmodels' fdr_bh")
except ImportError:
    print("  [SKIP] statsmodels unavailable")
# The unfloored null must be exact: it reduces to the binomial when every gene
# has the same probability, and must match brute-force enumeration when they
# differ. This matters because the empirical p is floored at 1/(R+1) and cannot
# reach a BH-significant value at all with a 769-motif family.
import run_motif_analysis as RMA  # noqa: E402

for n, pr, k in ((3, 0.5, 2), (10, 0.3, 5), (60, 0.2, 18)):
    got = RMA.poisson_binomial_sf(np.full((n, 1), pr), np.array([k]))[0]
    from scipy import stats as _st
    check(abs(got - _st.binom.sf(k - 1, n, pr)) < 1e-12,
          f"Poisson-binomial reduces to the binomial for equal p (n={n}, k={k})")
import itertools as _it
_pv = [0.1, 0.5, 0.9]
_want = sum(np.prod([q if b else 1 - q for b, q in zip(bits, _pv)])
            for bits in _it.product([0, 1], repeat=3) if sum(bits) >= 2)
check(abs(RMA.poisson_binomial_sf(np.array([[0.1], [0.5], [0.9]]),
                                  np.array([2]))[0] - _want) < 1e-12,
      "Poisson-binomial matches brute-force enumeration for unequal p")
check(RMA.poisson_binomial_sf(np.array([[0.3], [0.7]]), np.array([0]))[0] == 1.0,
      "P(X >= 0) is exactly 1")
check(RMA.N_SHUFFLES > 0 and
      abs(1 / (RMA.N_SHUFFLES + 1) * 769 / 1) > 0.05,
      f"the empirical p floor 1/{RMA.N_SHUFFLES + 1} cannot reach BH<0.05 over "
      f"769 motifs - which is why the unfloored test exists")

if enr_path.exists():
    enr = pd.read_csv(enr_path, sep="\t")
    bad = []
    for (sid,), d in enr.groupby(["set_id"]):
        if len(d) != int(d.bh_family_size.iloc[0]):
            bad.append((sid, len(d), int(d.bh_family_size.iloc[0])))
        re_adj = benjamini_hochberg(d.shuffle_p_raw.to_numpy())
        if not np.allclose(np.sort(re_adj), np.sort(d.shuffle_p_adj_BH.to_numpy()),
                           atol=1e-10):
            bad.append((sid, "recompute mismatch", ""))
    check(not bad, f"every committed BH family recomputes exactly (offenders: {bad[:3]})")
    check(bool((enr.bh_family_size == 769).all()),
          "the testing family is the whole 769-motif database, stated per row")
    check("poisson_binomial_p_adj_BH" in enr.columns,
          "the enrichment table carries the unfloored Poisson-binomial p-value")
    if "poisson_binomial_p_adj_BH" in enr.columns:
        for (sid,), d in enr.groupby(["set_id"]):
            re_adj = benjamini_hochberg(d.poisson_binomial_p_raw.to_numpy())
            if not np.allclose(np.sort(re_adj),
                               np.sort(d.poisson_binomial_p_adj_BH.to_numpy()),
                               atol=1e-10):
                bad.append((sid, "pbinom BH recompute mismatch", ""))
        check(not bad, "the Poisson-binomial BH family also recomputes exactly")
    # An empirical p can never be below 1/(R+1).
    summ = STAGE9 / "stage9_summary.json"
    if summ.exists():
        R = json.loads(summ.read_text())["shuffle_replicates"]
        check(float(enr.shuffle_p_raw.min()) >= 1 / (R + 1) - 1e-12,
              f"no empirical p is below the attainable floor 1/({R}+1)")

# ===========================================================================
print("\n8. Motif redundancy handling")
# ===========================================================================
check(RD.tf_of("NR1H4_HUMAN.H11MO.1.B") == "NR1H4",
      "a HOCOMOCO model id yields its transcription factor")
# A motif is maximally similar to itself and to its own reverse complement.
m1 = motifs[sorted(motifs)[0]]
check(abs(RD.pwm_similarity(m1, m1) - 1.0) < 1e-9,
      "a matrix is perfectly similar to itself")
check(RD.pwm_similarity(m1, m1[::-1, ::-1]) > 0.99,
      "a matrix is similar to its own reverse complement (orientation is handled)")
# Two identical matrices must cluster together; an unrelated one must not.
toy = {"A_HUMAN.H11MO.0.A": consensus, "B_HUMAN.H11MO.0.A": consensus.copy(),
       "C_HUMAN.H11MO.0.A": np.tile([[0.25, 0.25, 0.25, 0.25]], (4, 1))}
cl = RD.cluster_by_similarity(toy)
check(cl["A_HUMAN.H11MO.0.A"] == cl["B_HUMAN.H11MO.0.A"],
      "identical matrices land in one cluster")
check(cl["C_HUMAN.H11MO.0.A"] != cl["A_HUMAN.H11MO.0.A"],
      "a uniform matrix does not join them")
check(RD.cluster_by_similarity(toy) == cl, "clustering is deterministic")

# ===========================================================================
print("\n9. Track A reproduction and gene-level accounting")
# ===========================================================================
ta = STAGE9 / "trackA_reproduction.tsv"
tg = STAGE9 / "trackA_per_gene.tsv"
if ta.exists() and tg.exists():
    rep = pd.read_csv(ta, sep="\t")
    per = pd.read_csv(tg, sep="\t")
    orig = pd.read_csv(ROOT / "data/tables/promoter_motif_hits.csv")
    check(len(orig) == 90, f"the committed original table has {len(orig)} rows")
    check(int((rep.status == "matched").sum()) == len(orig),
          "every original row is matched by the re-run")
    check(int((rep.status != "matched").sum()) == 0,
          "the re-run produces no extra or missing rows")
    check(bool(rep.loc[rep.status.eq("matched"), "score_identical"].all()),
          "every matched row has an identical score")
    check(bool(rep.loc[rep.status.eq("matched"), "position_identical"].all()),
          "every matched row has an identical position")
    check(bool((per.sequence_length_bp == 2201).all()),
          "every reproduced promoter is 2,201 bp")
    # The saturation measurement that drives the interpretation.
    check(bool((per["n_motifs_above_threshold"] >= 58).all()
               and (per["n_motifs_above_threshold"] <= 80).all()),
          "58-80 of 769 motifs clear 0.85 in every promoter, as the run logs record")
    check(int(per.n_retained_by_original_rule.sum()) == 90,
          "the original's top-10 rule retains 90 rows in total")
else:
    print("  [SKIP] Track A outputs not present")

# ===========================================================================
print("\n10. Gene-to-coordinate mapping and unmapped reporting")
# ===========================================================================
mp = STAGE9 / "gene_coordinate_mapping.tsv"
if mp.exists():
    m = pd.read_csv(mp, sep="\t")
    check(m.scan_status.notna().all() and m.scan_status.ne("").all(),
          "every gene carries a scan status - none is dropped silently")
    for sid in ("B1_stability_60", "B4_granule_9"):
        d = m[m.set_id.eq(sid)]
        if len(d):
            check(len(d) == len(sets[sid]),
                  f"{sid}: all {len(sets[sid])} genes appear in the mapping table")
    scanned = m[m.sequence_available]
    if len(scanned):
        check(bool((scanned.sequence_length_bp > 0).all()),
              "every scanned gene has a non-empty sequence")
        check(bool(scanned.tss_source.astype(str).str.len().gt(0).all()),
              "every scanned gene records which TSS definition was used")
    ext = STAGE9 / "sequence_extraction_summary.tsv"
    if ext.exists():
        e = pd.read_csv(ext, sep="\t")
        check(bool((e.n_genes_requested ==
                    e.n_mapped_to_gencode + e.n_unmapped).all()),
              "requested = mapped + unmapped for every set, with no remainder")
else:
    print("  [SKIP] mapping table not present")

# ===========================================================================
print("\n11. Reproducible output ordering")
# ===========================================================================
for name, keys in (("motif_enrichment_results.tsv", ["set_id", "motif"]),
                   ("gene_coordinate_mapping.tsv", ["set_id", "original_identifier"]),
                   ("motif_scan_results.tsv", ["set_id", "gene", "motif"])):
    p_ = STAGE9 / name
    if not p_.exists():
        continue
    d = pd.read_csv(p_, sep="\t")
    if all(k in d.columns for k in keys):
        check(not d.duplicated(subset=keys).any(),
              f"{name} has no duplicate {keys} rows")
# The scanner's own output order must not depend on dict order.
if fa.exists():
    hm, rows_, cols_ = MC.hit_matrix({"b": seq, "a": seq}, motifs)
    check(rows_ == sorted(rows_) and cols_ == sorted(cols_),
          "hit-matrix rows and columns are returned in sorted order")

# ===========================================================================
print("\n12. External evidence: nothing cited that was not retrieved")
# ===========================================================================
ev = STAGE9 / "external_evidence.tsv"
lit = STAGE9 / "tf_literature_records.csv"
if ev.exists() and lit.exists():
    import re as _re
    e = pd.read_csv(ev, sep="\t", dtype=str)
    L = pd.read_csv(lit, dtype=str)
    L["pmid"] = L.pmid.fillna("").str.replace(r"\.0$", "", regex=True)
    retrieved = set(L.pmid) - {""}
    cited = {p for p in e.pmid.fillna("") if p}
    check(cited <= retrieved,
          f"every cited PMID was retrieved (missing: {sorted(cited - retrieved)[:4]})")

    def norm(s):
        return _re.sub(r"\s+", " ", _re.sub(r"<[^>]+>", "", str(s))).strip()

    meta = L.drop_duplicates("pmid").set_index("pmid")
    bad = []
    for _, r in e.iterrows():
        if not r.pmid or r.pmid not in meta.index:
            continue
        hay = norm(f"{meta.title.get(r.pmid,'')} {meta.abstract.get(r.pmid,'')}")
        if norm(r.supporting_quote) not in hay:
            bad.append((r.pmid, norm(r.supporting_quote)[:40]))
    check(not bad, f"every literature quote appears verbatim in its record "
                   f"(offenders: {bad[:3]})")
    check(e.question.astype(str).str.match(r"^\d ").all(),
          "every evidence row is tagged with which of the six questions it answers")
    check(e.caveat.astype(str).str.strip().ne("").all(),
          "every evidence row carries an explicit caveat")
else:
    print("  [SKIP] external evidence not present")

print("\n" + "=" * 74)
if failures:
    print(f"FAILED ({len(failures)}):")
    for f in failures:
        print("  -", f)
    sys.exit(1)
print("All Stage 9 tests passed.")
sys.exit(0)
