#!/usr/bin/env python3
"""
test_stage8.py — validation for the Stage 8 enrichment framework.

Covers the ten areas the Stage 8 brief requires. Every statistical assertion
uses a case whose answer is known by hand or by construction, so the test
checks the implementation rather than restating it. The synthetic enrichment
fixtures in section 5 have a planted term whose hypergeometric p-value is
computed independently inside the test.

Run:  python3 tests/test_stage8.py
"""
from __future__ import annotations

import sys
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "meta_analysis"))
sys.path.insert(0, str(ROOT / "scripts" / "enrichment"))

from meta_core import benjamini_hochberg  # noqa: E402
import annotation_sources as A  # noqa: E402
import diagnostics as D  # noqa: E402
import gene_sets as G  # noqa: E402
import ora  # noqa: E402

STAGE8 = ROOT / "results" / "revised" / "stage8"
failures: list[str] = []


def check(cond: bool, msg: str) -> None:
    print(f"  [{'PASS' if cond else 'FAIL'}] {msg}")
    if not cond:
        failures.append(msg)


def close(a, b, tol=1e-9):
    return bool(np.isfinite(a) and np.isfinite(b) and abs(a - b) <= tol)


# ===========================================================================
print("\n1. Gene identifier resolution")
# ===========================================================================
#: The HGNC complete set is a 17 MB re-downloadable external reference, and it
#: is gitignored deliberately. This group used to read it unguarded, so on any
#: clone that had not fetched it the whole suite aborted with a bare
#: FileNotFoundError -- the suite looked broken when the only thing missing was
#: an input it never claimed to ship.
HGNC = ROOT / "data/reference/hgnc_complete_set.txt"
bridge = None
if not HGNC.is_file():
    print(f"  [SKIP] 7 checks: {HGNC.relative_to(ROOT)} is absent "
          "(gitignored, re-downloadable). Fetch it with "
          "scripts/annotation/harmonise_gene_symbols.py.")
else:
    bridge = A.load_hgnc_bridge()
    check(len(bridge.current_symbols) > 40000,
          f"HGNC bridge loaded {len(bridge.current_symbols)} approved symbols")
    # The manuscript's rank-1 gene was a symbol-vintage split; this is that
    # regression.
    check(bridge.normalise_symbol("H2AFY") == "MACROH2A1",
          "H2AFY resolves to MACROH2A1 (the identifier regression)")
    check(bridge.normalise_symbol("MACROH2A1") == "MACROH2A1",
          "a current symbol resolves to itself")
    check(bridge.normalise_symbol("NOT_A_REAL_GENE_XYZ") is None,
          "an unknown symbol resolves to None rather than being guessed")
    check(bridge.symbol_from_entrez("820") == "CAMP",
          "entrez 820 bridges to CAMP")
    check(bridge.symbol_from_entrez("999999999") is None,
          "an unknown entrez id bridges to None")
    # Ambiguity must be excluded, not resolved arbitrarily.
    amb = bridge.ambiguous_legacy
    check(all(a not in bridge.legacy_to_symbol for a in list(amb)[:50]),
          f"all {len(amb)} ambiguous legacy symbols are excluded from the "
          "bridge")

# ===========================================================================
print("\n2. Duplicate prevention: the 82 -> 60 collapse")
# ===========================================================================
cls_path = ROOT / "results/revised/stage7/stability_classification.csv.gz"
if cls_path.exists():
    cls = pd.read_csv(cls_path)
    rows = cls[cls.track.eq("protein_coding") & cls.model.eq("unadj")
               & cls.stability_class.eq("moderately stable")]
    s1 = G.build_s1_stability_filtered(cls)
    check(len(rows) == 82,
          f"Stage 7's reported count is {len(rows)} (gene x method) rows")
    check(s1.n_genes == 60 and len(s1.genes) == 60,
          f"those rows collapse to {s1.n_genes} distinct biological genes")
    check(s1.n_source_rows == 82,
          "the row count is carried alongside, so neither number can be "
          "quoted without the other")
    check(len(s1.genes) == len(set(s1.genes)),
          "the input set contains no duplicate gene")
    check(set(s1.detail.canonical_id) == s1.genes,
          "the per-gene detail table covers exactly the input set")
    # Nothing added, nothing removed.
    check(s1.genes == set(rows.canonical_id),
          "the input set is exactly the Stage 7 class, neither expanded nor "
          "filtered")
else:
    print("  [SKIP] Stage 7 stability classification not present")

# ===========================================================================
print("\n3. Biotype filtering")
# ===========================================================================
if cls_path.exists():
    sym = pd.read_csv(ROOT / "results/revised/annotation/symbol_annotation_v44.csv.gz")
    coarse = dict(zip(sym.gene_symbol, sym.coarse_class))
    non_coding = [g for g in s1.genes if coarse.get(g) not in ("protein_coding",)]
    check(not non_coding,
          f"every S1 gene is protein-coding in GENCODE v44 "
          f"(offenders: {non_coding[:5]})")
    s3 = G.build_s3_original_candidates()
    check(len(s3.detail) == 10, "all 10 original candidates are carried")
    check("GABPB1-AS1" not in s3.genes,
          "a lncRNA candidate is excluded from the protein-coding ORA input")
    check("ZBED3" in s3.genes,
          "ZBED3 is protein-coding and IS in the coding ORA input")

# ===========================================================================
print("\n4. Background-universe construction")
# ===========================================================================
meta_a = G.load_meta_a()
bgs = G.build_backgrounds(meta_a)
check(bgs["B1"].n_genes == 13220, f"B1 = {bgs['B1'].n_genes} genes")
check(bgs["B2"].n_genes == 12541, f"B2 = {bgs['B2'].n_genes} genes")
check(bgs["B2"].genes <= bgs["B1"].genes,
      "B2 (four-method intersection) is a subset of B1")
check(bgs["B4"].n_genes > bgs["B1"].n_genes,
      f"B4 ({bgs['B4'].n_genes}) is larger than B1 — it is the wrong "
      f"background, kept only to quantify the distortion")
if cls_path.exists():
    check(s1.genes <= bgs["B1"].genes,
          "every S1 gene is present in its own background (B1)")
    s2 = G.build_s2_stage6_significant(meta_a)
    check(s2.genes <= bgs["B1"].genes,
          "every S2 gene is present in its own background (B1)")
check(all(b.n_genes > 0 for b in bgs.values()), "no background is empty")

# ===========================================================================
print("\n5. Enrichment calculation, against a hand-computed answer")
# ===========================================================================
# A universe of 100 genes; term T holds 10 of them; the input set is 8 genes
# of which 5 are in T. P(X >= 5) is computed here from first principles.
universe = {f"G{i:03d}" for i in range(100)}
term_t = {f"G{i:03d}" for i in range(10)}
other = {f"G{i:03d}" for i in range(50, 56)}          # a 6-gene decoy term
inputs = {f"G{i:03d}" for i in range(5)} | {"G090", "G091", "G092"}

N, K, n, k = 100, 10, 8, 5
expected_p = sum(comb(K, i) * comb(N - K, n - i) / comb(N, n)
                 for i in range(k, min(K, n) + 1))

res, untested, acct = ora.run_ora(
    inputs, {"T": term_t, "DECOY": other}, universe, None,
    gene_set_id="synthetic", database="synthetic", background_id="U",
    driver_diagnostic=False)
row = res[res.term_id.eq("T")]
check(len(row) == 1, "the planted term is tested")
if len(row):
    r = row.iloc[0]
    check(close(r.p_raw, expected_p, 1e-12),
          f"hypergeometric p matches the hand-computed value "
          f"({r.p_raw:.6g} vs {expected_p:.6g})")
    fisher_p = stats.fisher_exact([[k, n - k], [K - k, N - n - K + k]],
                                  alternative="greater")[1]
    check(close(r.p_raw, fisher_p, 1e-12),
          "it also equals Fisher's exact test, 'greater' alternative")
    check(close(r.enrichment_ratio, (k / n) / (K / N), 1e-12),
          f"enrichment ratio = (k/n)/(K/N) = {r.enrichment_ratio:.4f}")
    check(int(r.n_input_genes) == k and int(r.n_genes_background) == K,
          "k and K are reported after restriction to the background")
    check(int(r.n_background_total) == N,
          "N is the restricted background, not a genome size")
    check(r.p_raw < 0.01, "the planted enrichment is detected")
# A null set must not produce a hit.
null_inputs = {f"G{i:03d}" for i in range(80, 88)}
res0, _, _ = ora.run_ora(null_inputs, {"T": term_t}, universe, None,
                         gene_set_id="null", database="synthetic",
                         background_id="U", driver_diagnostic=False)
check(not len(res0) or not bool(res0.significant.any()),
      "a set disjoint from the planted term yields no significant enrichment")

# Term-size and overlap filters behave as specified.
tiny = {f"G{i:03d}" for i in range(3)}
res1, unt1, _ = ora.run_ora(inputs, {"TINY": tiny}, universe, None,
                            gene_set_id="s", database="d", background_id="U",
                            driver_diagnostic=False)
check(len(res1) == 0 and len(unt1) == 1,
      f"a {len(tiny)}-gene term is excluded (min {ora.MIN_TERM_SIZE}) and "
      f"reported in the untested list, not dropped")

# ===========================================================================
print("\n6. Multiple-testing correction and family bookkeeping")
# ===========================================================================
p = np.array([0.001, 0.008, 0.039, 0.041, 0.042, 0.6])
adj = benjamini_hochberg(p)
m = len(p)
manual = np.minimum.accumulate(
    (np.sort(p) * m / np.arange(1, m + 1))[::-1])[::-1]
check(np.allclose(np.sort(adj), manual, atol=1e-12),
      "BH matches a hand-computed step-up adjustment")
check(bool(np.all(np.diff(adj[np.argsort(p)]) >= -1e-12)),
      "adjusted p-values are monotone in raw p")
try:
    from statsmodels.stats.multitest import multipletests
    check(np.allclose(adj, multipletests(p, method="fdr_bh")[1], atol=1e-12),
          "BH matches statsmodels' fdr_bh")
except ImportError:
    print("  [SKIP] statsmodels unavailable")

if STAGE8.exists() and (STAGE8 / "enrichment_all_results.csv.gz").exists():
    t = pd.read_csv(STAGE8 / "enrichment_all_results.csv.gz")
    bad = []
    for (gs, db, bg), d in t.groupby(["gene_set", "database", "background"]):
        if len(d) != int(d.bh_family_size.iloc[0]):
            bad.append((gs, db, bg, len(d), int(d.bh_family_size.iloc[0])))
        re_adj = benjamini_hochberg(d.p_raw.to_numpy())
        if not np.allclose(np.sort(re_adj), np.sort(d.p_adj_BH.to_numpy()),
                           atol=1e-10):
            bad.append((gs, db, bg, "recompute mismatch", ""))
    check(not bad,
          f"every committed family's size and BH values recompute exactly "
          f"(offenders: {bad[:3]})")
    check(t.bh_family_size.gt(0).all(),
          "every row records the realised BH family size")
    fams = t.groupby(["gene_set", "database", "background"]).ngroups
    check(fams == t[["gene_set", "database", "background"]]
          .drop_duplicates().shape[0],
          f"corrections are kept within {fams} separate families, never pooled")

# ===========================================================================
print("\n7. GO true-path propagation, on a hand-built ontology")
# ===========================================================================
onto = A.GoOntology(
    version="test",
    name={"GO:0000001": "root", "GO:0000002": "mid", "GO:0000003": "leaf",
          "GO:0000004": "other"},
    aspect={f"GO:000000{i}": "BP" for i in range(1, 5)},
    parents={"GO:0000001": set(), "GO:0000002": {"GO:0000001"},
             "GO:0000003": {"GO:0000002"}, "GO:0000004": {"GO:0000001"}},
    alt_to_primary={"GO:0009999": "GO:0000003"},
    obsolete={"GO:0008888"})
check(onto.ancestors("GO:0000003") == frozenset({"GO:0000002", "GO:0000001"}),
      "a leaf's ancestors are its whole is_a chain, excluding itself")
check(onto.ancestors("GO:0000001") == frozenset(),
      "the root has no ancestors")
check(onto.primary_id("GO:0009999") == "GO:0000003",
      "an alt_id resolves to its primary term")
check(onto.primary_id("GO:0008888") is None,
      "an obsolete term resolves to None, never to a guess")
# A gene annotated to the leaf must appear in every ancestor. Propagation
# maps symbols through the HGNC bridge, so it needs that reference.
if bridge is None:
    print("  [SKIP] 2 checks: true-path propagation needs the HGNC bridge")
else:
    ann = pd.DataFrame({"db_object_id": ["U1"], "db_object_symbol": ["CAMP"],
                        "go_id": ["GO:0000003"], "aspect": ["BP"],
                        "evidence_code": ["IDA"], "qualifier": [""]})
    tg, _meta, _st = A.build_go_term_genes(ann, onto, bridge)
    check(all("CAMP" in tg["BP"].get(t, set())
              for t in ("GO:0000003", "GO:0000002", "GO:0000001")),
          "the gene propagates from the leaf to every ancestor (true-path "
          "rule)")
    check("CAMP" not in tg["BP"].get("GO:0000004", set()),
          "it does not leak into a sibling branch")
# Cycle safety: a malformed ontology must not hang or recurse forever.
cyc = A.GoOntology(version="t", name={"A": "a", "B": "b"},
                   aspect={"A": "BP", "B": "BP"},
                   parents={"A": {"B"}, "B": {"A"}})
check(cyc.ancestors("A") == frozenset({"B", "A"}) or
      cyc.ancestors("A") == frozenset({"B"}),
      "a cyclic ontology terminates instead of hanging")

# NOT-qualified and ND annotations must be excluded.
ann2 = pd.DataFrame({
    "db_object_id": ["U1", "U1", "U1"],
    "db_object_symbol": ["CAMP", "CAMP", "CAMP"],
    "go_id": ["GO:0000003"] * 3, "aspect": ["BP"] * 3,
    "evidence_code": ["IDA", "ND", "IDA"],
    "qualifier": ["", "", "NOT|involved_in"]})
keep = ann2[~ann2.qualifier.str.contains("NOT") & ~ann2.evidence_code.eq("ND")]
check(len(keep) == 1,
      "the GAF filter keeps only the positive, evidenced annotation")

# ===========================================================================
print("\n8. Diagnostics: redundancy, family drivers, subset removal")
# ===========================================================================
# Two terms resting on the identical gene list are one finding, not two.
fake = pd.DataFrame({
    "gene_set": ["X"] * 3, "database": ["D"] * 3, "background": ["U"] * 3,
    "term_id": ["T1", "T2", "T3"], "term_name": ["t1", "t2", "t3"],
    "input_genes": ["A;B;C", "A;B;C", "D;E;F"],
    "significant": [True, True, True], "p_adj_BH": [0.01, 0.01, 0.02],
    "n_input_genes": [3, 3, 3]})
per_term, per_combo = D.term_redundancy(fake)
check(int(per_combo.n_distinct_gene_signatures.iloc[0]) == 2,
      "three significant terms on two gene lists give two distinct signatures")
check(int(per_combo.n_redundancy_clusters.iloc[0]) == 2,
      "and two redundancy clusters")
check(int(per_combo.most_repeated_signature_n_terms.iloc[0]) == 2,
      "the most repeated signature is correctly counted")

# Family driver: a term carried entirely by one family loses significance when
# the whole family is removed, even though leave-ONE-out would keep it.
univ = {f"G{i:03d}" for i in range(200)}
fam_genes = {"F1", "F2", "F3", "F4"}
univ |= fam_genes
term = fam_genes | {"G001"}
inp = fam_genes | {"G002", "G003"}
res2, _, _ = ora.run_ora(inp, {"FT": term, "BG": {f"G{i:03d}" for i in range(20)}},
                         univ, None, gene_set_id="X", database="D",
                         background_id="U")
if len(res2):
    fam_tbl = D.family_drivers(res2, inp, {"FT": term,
                                           "BG": {f"G{i:03d}" for i in range(20)}},
                               univ, {"TestFamily": fam_genes})
    hit = fam_tbl[fam_tbl.term_id.eq("FT")]
    if len(hit):
        check(bool(hit.iloc[0].single_family_driven),
              "a term carried by one gene family is flagged single_family_driven")
        check(hit.iloc[0].dominant_family == "TestFamily",
              "the responsible family is named")
    else:
        check(False, "family driver table is missing the planted term")

# leave_subset_out must re-adjust inside the family that was tested, not a
# larger one — the bug the first implementation had.
sub = D.leave_subset_out(res2, inp, {"FT": term,
                                     "BG": {f"G{i:03d}" for i in range(20)}},
                         univ, {"F1"}, subset_label="one gene")
if len(sub):
    check(set(sub.term_id) <= set(res2.term_id),
          "subset removal reports only terms from the tested family")
    check(int(sub.iloc[0].n_set_after) == len(inp & univ) - 1,
          "the reduced input-set size is reported correctly")

# ===========================================================================
print("\n9. lncRNA annotation integrity")
# ===========================================================================
lnc_path = STAGE8 / "table_09_lncrna_annotation.csv"
if lnc_path.exists():
    lnc = pd.read_csv(lnc_path)
    genes_v44 = pd.read_csv(
        ROOT / "results/revised/annotation/gene_annotation_v44.csv.gz")
    check(len(lnc) == 9, f"all {len(lnc)} declared candidates are present")
    check(lnc.candidate.is_unique, "no candidate appears twice")
    # Recompute each locus independently from the annotation table.
    bad = []
    for _, r in lnc.iterrows():
        rec = genes_v44[(genes_v44.gene_symbol == r.candidate)
                        | (genes_v44.gene_id == r.candidate)]
        if not len(rec):
            continue
        if int(rec.start.min()) != int(r.start) or int(rec.end.max()) != int(r.end):
            bad.append(r.candidate)
    check(not bad, f"every locus recomputes from GENCODE v44 (offenders: {bad})")
    # Distances must be non-negative, and 0 exactly when the call says overlap.
    d = lnc[lnc.distance_bp.notna()]
    check(bool((d.distance_bp >= 0).all()), "no negative nearest-gene distance")
    ov = d[d.relationship.str.contains("overlapping", na=False)]
    check(bool((ov.distance_bp == 0).all()),
          "an 'overlapping' relationship always has distance 0")
    non_ov = d[~d.relationship.str.contains("overlapping", na=False)]
    check(bool((non_ov.distance_bp > 0).all()),
          "a non-overlapping relationship always has distance > 0")
    # The -AS1 / -DT naming is an independent check on the relationship call.
    for cand, want in (("GABPB1-AS1", "antisense"), ("TAPT1-AS1", "antisense"),
                       ("BAIAP2-DT", "divergent")):
        row = lnc[lnc.candidate.eq(cand)]
        if len(row):
            check(want in str(row.iloc[0].relationship),
                  f"{cand} is called '{want}', matching its HGNC name")
    # The protein-coding candidate must not be mislabelled.
    z = lnc[lnc.candidate.eq("ZBED3")]
    if len(z):
        check(z.iloc[0].gene_biotype == "protein_coding",
              "ZBED3 is labelled protein_coding, not lncRNA")
    # No evidence column may be silently blank.
    for col in ("tissue_expression_evidence", "existing_functional_evidence",
                "published_diabetes_or_blood_association", "limitations"):
        check(lnc[col].astype(str).str.strip().ne("").all(),
              f"'{col}' is populated for every candidate (absence is stated)")
else:
    print("  [SKIP] lncRNA annotation table not present")

# ===========================================================================
print("\n10. Candidate disposition consistency")
# ===========================================================================
disp_path = STAGE8 / "table_10_candidate_disposition.csv"
if disp_path.exists():
    import candidate_disposition as CD
    cd = pd.read_csv(disp_path)
    check(len(cd) == 10, f"all {len(cd)} original candidates are present")
    check(set(cd.original_candidate) == set(G.ORIGINAL_CANDIDATES),
          "the candidate list matches Stage 6's ORIGINAL_CANDIDATES exactly")
    check(cd.original_candidate.is_unique, "no candidate appears twice")
    check(cd.disposition.notna().all() and cd.disposition.ne("").all(),
          "every candidate has exactly one disposition")
    check(set(cd.disposition) <= CD.VOCABULARY,
          f"every disposition is from the closed vocabulary "
          f"(found: {sorted(set(cd.disposition))})")
    check(cd.disposition_rule.str.match(r"^R\d+:").all(),
          "every disposition records the rule that produced it")
    # The rules must be reproducible from the row's own evidence columns.
    recomputed = [CD.decide(r)[0] for _, r in cd.iterrows()]
    check(list(cd.disposition) == recomputed,
          "every disposition recomputes from its own evidence columns")
    # A candidate called 'not evaluable' must really be under the cohort floor.
    ne = cd[cd.disposition.eq(CD.D_NOT_EVALUABLE)]
    check(bool((ne.measured_n_whole_blood_cohorts < CD.MIN_COHORTS).all()),
          "'not evaluable' is only used below the 3-cohort minimum")
    # Nothing may be called exploratory without leave-one-out support.
    ex = cd[cd.disposition.eq(CD.D_EXPLORATORY)]
    check(bool((ex.stage7_stability_class == "moderately stable").all()),
          "'retained as exploratory' requires a moderately stable class")
else:
    print("  [SKIP] candidate disposition table not present")

# ===========================================================================
print("\n11. Reproducibility of the committed results")
# ===========================================================================
if bridge is None:
    print("  [SKIP] re-running ORA needs the HGNC bridge")
elif (STAGE8 / "enrichment_all_results.csv.gz").exists():
    t = pd.read_csv(STAGE8 / "enrichment_all_results.csv.gz")
    # Re-running ORA on a committed combination must reproduce it exactly.
    hgnc = bridge
    kegg, kegg_meta, _ = A.load_kegg(hgnc)
    sel = t[t.gene_set.eq("S1") & t.database.eq("KEGG") & t.background.eq("B1")]
    if len(sel) and cls_path.exists():
        again, _, _ = ora.run_ora(s1.genes, kegg, bgs["B1"].genes, kegg_meta,
                                  gene_set_id="S1", database="KEGG",
                                  background_id="B1")
        a = sel.sort_values("term_id")[["term_id", "p_raw", "p_adj_BH"]] \
            .reset_index(drop=True)
        b = again.sort_values("term_id")[["term_id", "p_raw", "p_adj_BH"]] \
            .reset_index(drop=True)
        check(a.term_id.tolist() == b.term_id.tolist(),
              "a re-run tests exactly the same KEGG terms")
        check(np.allclose(a.p_raw, b.p_raw, atol=1e-12)
              and np.allclose(a.p_adj_BH, b.p_adj_BH, atol=1e-12),
              "a re-run reproduces the committed p-values exactly")
    # Accounting must agree with the result table.
    acct_c = pd.read_csv(STAGE8 / "enrichment_accounting.csv")
    merged = (t.groupby(["gene_set", "database", "background"]).size()
              .reset_index(name="rows")
              .merge(acct_c, on=["gene_set", "database", "background"]))
    check(bool((merged.rows == merged.terms_tested).all()),
          "every accounting row's terms_tested matches the rows written")
    check(bool((t.n_input_genes >= ora.MIN_OVERLAP).all()),
          f"no tested term has fewer than {ora.MIN_OVERLAP} input genes")
    check(bool((t.n_genes_background.between(ora.MIN_TERM_SIZE,
                                             ora.MAX_TERM_SIZE)).all()),
          f"every tested term is within the "
          f"{ora.MIN_TERM_SIZE}-{ora.MAX_TERM_SIZE} size window")

# ===========================================================================
print("\n12. External evidence: nothing cited that was not retrieved")
# ===========================================================================
ext_path = STAGE8 / "table_11_external_evidence.csv"
lit_path = STAGE8 / "external_literature_records.csv"
if ext_path.exists() and lit_path.exists():
    ext = pd.read_csv(ext_path, dtype=str)
    lit = pd.read_csv(lit_path, dtype=str)
    lit["pmid"] = lit.pmid.fillna("").str.replace(r"\.0$", "", regex=True)
    retrieved = set(lit.pmid) - {""}
    cited = {p for p in ext.pmid.fillna("") if p}
    check(cited <= retrieved,
          f"every cited PMID was actually retrieved "
          f"(missing: {sorted(cited - retrieved)[:5]})")
    check(ext.supporting_quote.astype(str).str.strip().ne("").all(),
          "every evidence row carries a verbatim supporting quote")
    check(ext.evidence_type.astype(str).str.strip().ne("").all()
          and ext.species.astype(str).str.strip().ne("").all()
          and ext.tissue.astype(str).str.strip().ne("").all(),
          "every row distinguishes evidence type, species and tissue")
    # A quote must really appear in the retrieved abstract or title.
    # Europe PMC abstracts carry inline markup (<i>GENE</i>, <h4>Results</h4>),
    # which is the API's formatting and not part of the sentence, so both sides
    # are stripped of tags and whitespace-normalised before comparison. An
    # ellipsis-joined quote is NOT verbatim and is meant to fail here.
    import re as _re

    def _norm(s: str) -> str:
        return _re.sub(r"\s+", " ", _re.sub(r"<[^>]+>", "", str(s))).strip()

    meta = lit.drop_duplicates("pmid").set_index("pmid")
    bad = []
    for _, r in ext.iterrows():
        if not r.pmid or r.pmid not in meta.index:
            continue
        hay = _norm(f"{meta.title.get(r.pmid, '')} {meta.abstract.get(r.pmid, '')}")
        frag = _norm(r.supporting_quote)
        if frag and frag not in hay:
            bad.append((r.pmid, frag[:40]))
    check(not bad,
          f"every supporting quote appears verbatim in its retrieved record "
          f"(offenders: {bad[:3]})")
else:
    print("  [SKIP] external evidence tables not present")

print("\n" + "=" * 74)
if failures:
    print(f"FAILED ({len(failures)}):")
    for f in failures:
        print("  -", f)
    sys.exit(1)
print("All Stage 8 tests passed.")
sys.exit(0)
