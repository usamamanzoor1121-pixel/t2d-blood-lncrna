#!/usr/bin/env python3
"""
run_motif_analysis.py — Stage 9 Phase D: the statistics the original never had.

THE QUESTION THE ORIGINAL COULD NOT ASK. `04_motif_analysis.py` reports which
motifs reach 85% of their own maximum PWM score in a promoter. It has no
background, no null model, no p-value and no correction, so it cannot say
whether reaching that score is surprising. The audit measured the consequence:
58-80 of 769 motifs clear the threshold in *every* promoter tested, including
the lncRNA and pseudogene ones.

This script supplies the missing comparison, against two backgrounds:

  shuffle  - dinucleotide-preserving shuffles of the very same promoters.
             Length, base composition and dinucleotide frequencies are matched
             by construction, so the only thing that differs is the order of
             the bases. The empirical p-value is the fraction of shuffle
             replicates whose hit count across the gene set is at least the
             observed count.
  promoter - real promoters of genes drawn from the Stage 6 eligible universe
             (whole-blood-measurable protein-coding genes), compared by Fisher's
             exact test. This asks a different and harder question: is this set
             unusual *among promoters*, not merely unusual among random DNA.

A whole-genome or uniform-random background is not used: it would make promoter
sequence trivially distinguishable, which is the error Stage 8 documented in a
different guise.

ALL PARAMETERS WERE FIXED IN THE AUDIT BEFORE ANY RESULT WAS SEEN: the 0.85
primary threshold with its 0.80/0.90/0.95 sweep, the -2000/+200 primary window
with its two alternatives, the transcript-selection rule, and the leave-one-
gene-out requirement for small sets.

Reads only the sequence cache; run `fetch_promoters.py` first (needs network).

Usage:  python3 scripts/motif/run_motif_analysis.py
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "meta_analysis"))

from meta_core import benjamini_hochberg  # noqa: E402
import gene_sets_stage9 as GS  # noqa: E402
import motif_core as MC  # noqa: E402
import promoter_sequences as PS  # noqa: E402
import redundancy as RD  # noqa: E402

OUT = Path("results/revised/stage9")
CACHE_NPZ = OUT / "score_matrix_cache.npz"

#: Shuffle replicates per sequence. Fixed here; the smallest attainable
#: empirical p-value is 1/(R+1).
N_SHUFFLES = 50
SHUFFLE_SEED = 20261113
ALPHA = 0.05

#: Sets carried through the full statistical analysis.
TESTED_SETS = ["B1_stability_60", "B2_all_four_methods", "B3_cohort_dependent",
               "B4_granule_9", "B4b_granule_minus_PCB"]


def load_sequences(genes, level="gene", upstream=PS.UPSTREAM,
                   downstream=PS.DOWNSTREAM) -> tuple[dict, dict, list, list]:
    """Cached promoter sequences for `genes`. Returns (seqs, intervals, unmapped, uncached)."""
    intervals, unmapped = PS.gencode_intervals(set(genes), level=level,
                                               upstream=upstream,
                                               downstream=downstream)
    seqs, uncached = {}, []
    for gene, iv in intervals.items():
        s = PS.read_cached(iv)
        if s is None:
            uncached.append(gene)
        else:
            seqs[gene] = s
    return seqs, intervals, unmapped, uncached


def score_sequences(seqs: dict[str, str], motifs: dict, label: str,
                    store: dict) -> np.ndarray:
    """Best score fraction per (sequence, motif), memoised across calls."""
    names = sorted(seqs)
    motif_names = sorted(motifs)
    mat = np.zeros((len(names), len(motif_names)))
    for i, n in enumerate(names):
        key = f"{n}|{hashlib.sha256(seqs[n].encode()).hexdigest()[:16]}"
        if key not in store:
            fr = MC.max_score_fractions(seqs[n], motifs)
            store[key] = np.array([fr[m] for m in motif_names])
        mat[i] = store[key]
    return mat


def poisson_binomial_sf(p: np.ndarray, k_obs: np.ndarray) -> np.ndarray:
    """P(X >= k_obs) where X = sum of independent Bernoulli(p_i), per motif.

    WHY THIS IS HERE. The empirical p-value from R shuffles cannot go below
    1/(R+1). With R=50 that floor is 0.0196, and with 769 motifs in the BH
    family the best attainable adjusted p at rank 1 is 0.0196 x 769 = 15.1 -
    so **no motif could reach BH < 0.05 no matter how strong its signal**.
    Reaching a 6.5e-5 raw p by permutation alone would need ~15,400 replicates
    per promoter. Reporting "nothing is significant" from the floored statistic
    alone would present a limit of the design as a property of the biology.

    So the same shuffles are used a second way: each gene's per-motif hit
    probability is estimated from its own shuffles, and the null distribution of
    the count across the set is the exact Poisson-binomial over those
    probabilities. That is continuous and unfloored.

    ASSUMPTIONS, STATED. (i) Hits are independent across genes given the
    shuffle model - reasonable here, since the promoters are unrelated loci.
    (ii) Each p_i is estimated from R draws and carries sampling error; a
    Jeffreys (h+0.5)/(R+1) shrinkage is applied by the caller so that a gene
    with zero shuffle hits cannot contribute probability exactly 0 and make the
    tail collapse to an artificially tiny value.

    `p` is (n_genes x n_motifs); `k_obs` is (n_motifs,).
    """
    n_genes, n_motifs = p.shape
    # dist[m, k] = P(exactly k hits among the genes processed so far)
    dist = np.zeros((n_motifs, n_genes + 1))
    dist[:, 0] = 1.0
    for i in range(n_genes):
        pi = p[i][:, None]
        shifted = np.zeros_like(dist)
        shifted[:, 1:] = dist[:, :-1]
        dist = dist * (1 - pi) + shifted * pi
    ks = np.arange(n_genes + 1)[None, :]
    return np.where(ks >= k_obs[:, None], dist, 0.0).sum(axis=1)


def shuffle_null(seqs: dict[str, str], motifs: dict, threshold: float,
                 n_rep: int = N_SHUFFLES, seed: int = SHUFFLE_SEED,
                 cache: dict | None = None,
                 ) -> np.ndarray:
    """(n_rep x n_genes x n_motifs) boolean hits in the shuffled promoters.

    The per-gene indicators are kept rather than collapsed to a per-replicate
    count, because the leave-one-gene-out diagnostic has to **recount** the null
    over the retained genes. Scaling an aggregate count by (n-1)/n would shift
    the mean while leaving the distribution's shape wrong, which would produce
    an invalid p-value - the kind of error this stage exists to find, not to
    commit. Memory is modest: 50 x 60 x 769 booleans is ~2.3 MB.
    """
    motif_names = sorted(motifs)
    genes = sorted(seqs)
    cache = {} if cache is None else cache
    hits = np.zeros((n_rep, len(genes), len(motif_names)), dtype=bool)
    for gi, gene in enumerate(genes):
        # Memoised per gene: B2, B4 and B4b are subsets of B1, so without this
        # the same promoter would be shuffled and rescanned several times.
        if gene not in cache:
            g = np.zeros((n_rep, len(motif_names)), dtype=bool)
            for r in range(n_rep):
                rng = np.random.default_rng([seed, MC.stable_seed(gene), r])
                sh = MC.shuffle_dinucleotide(seqs[gene], rng)
                fr = MC.max_score_fractions(sh, motifs)
                g[r] = np.array([fr[m] >= threshold for m in motif_names],
                                dtype=bool)
            cache[gene] = g
        hits[:, gi] = cache[gene]
    return hits


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    t_start = time.time()
    motifs = MC.parse_meme_original()
    motif_names = sorted(motifs)
    print(f"motifs: {len(motifs)}")

    sets = GS.build_all_sets()
    GS.set_provenance().to_csv(OUT / "motif_input_sets.tsv", sep="\t", index=False)

    store: dict[str, np.ndarray] = {}
    shuffle_cache: dict[str, np.ndarray] = {}
    mapping_rows, extraction_rows, scan_rows = [], [], []
    observed: dict[str, tuple[dict, np.ndarray]] = {}

    # ------------------------------------------------ observed promoters ----
    for set_id in sets:
        genes = sets[set_id]
        seqs, intervals, unmapped, uncached = load_sequences(genes)
        mat = score_sequences(seqs, motifs, set_id, store) if seqs else np.zeros((0, len(motif_names)))
        observed[set_id] = (seqs, mat)

        for gene in sorted(genes):
            iv = intervals.get(gene)
            seq = seqs.get(gene)
            mapping_rows.append({
                "set_id": set_id, "original_identifier": gene,
                "canonical_identifier": gene,
                "gencode_locus": (f"{iv.chrom}:{iv.start}-{iv.end}" if iv else ""),
                "strand": (iv.strand if iv else ""),
                "tss": (iv.tss if iv else ""),
                "tss_source": (iv.tss_source if iv else ""),
                "promoter_window": (f"-{iv.upstream}/+{iv.downstream}" if iv else ""),
                "sequence_available": seq is not None,
                "sequence_length_bp": len(seq) if seq else 0,
                "scan_status": ("scanned" if seq else
                                "no GENCODE v44 record" if gene in unmapped else
                                "sequence not in cache (fetch failed)"),
            })
        extraction_rows.append({
            "set_id": set_id, "n_genes_requested": len(genes),
            "n_mapped_to_gencode": len(genes) - len(unmapped),
            "n_unmapped": len(unmapped), "unmapped_genes": ";".join(unmapped),
            "n_sequences_extracted": len(seqs),
            "n_sequences_missing": len(uncached),
            "missing_genes": ";".join(sorted(uncached)),
            "mean_length_bp": float(np.mean([len(s) for s in seqs.values()])) if seqs else 0.0,
            "mean_gc_fraction": float(np.mean([MC.gc_fraction(s) for s in seqs.values()])) if seqs else float("nan"),
        })
        for i, gene in enumerate(sorted(seqs)):
            for j, m in enumerate(motif_names):
                if mat[i, j] >= min(MC.THRESHOLD_SWEEP):
                    scan_rows.append({"set_id": set_id, "gene": gene, "motif": m,
                                      "tf": RD.tf_of(m),
                                      "score_frac_of_max": round(float(mat[i, j]), 4)})
        print(f"  {set_id:<24} genes={len(genes):<4} mapped={len(genes)-len(unmapped):<4} "
              f"sequences={len(seqs):<4} missing={len(uncached)}")

    pd.DataFrame(mapping_rows).to_csv(OUT / "gene_coordinate_mapping.tsv",
                                      sep="\t", index=False)
    pd.DataFrame(extraction_rows).to_csv(OUT / "sequence_extraction_summary.tsv",
                                         sep="\t", index=False)
    pd.DataFrame(scan_rows).to_csv(OUT / "motif_scan_results.tsv",
                                   sep="\t", index=False)

    # -------------------------------------------- real-promoter background --
    bg_pool = GS.background_gene_pool(
        exclude=set(sets["B1_stability_60"]) | set(sets["C_lncRNA"]),
        n=200, seed=20261113)
    bg_seqs, _, _, bg_uncached = load_sequences(bg_pool)
    bg_mat = score_sequences(bg_seqs, motifs, "background", store) if bg_seqs \
        else np.zeros((0, len(motif_names)))
    print(f"\nreal-promoter background: {len(bg_seqs)} promoters available "
          f"(of {len(bg_pool)} sampled; {len(bg_uncached)} not cached)")

    # ----------------------------------------------------- enrichment -------
    enrich_rows, contrib_rows = [], []
    for set_id in TESTED_SETS:
        seqs, mat = observed[set_id]
        n = len(seqs)
        if n == 0:
            continue
        genes_sorted = sorted(seqs)
        hits = mat >= MC.DEFAULT_THRESHOLD
        k_obs = hits.sum(axis=0)

        print(f"\n[{set_id}] n={n}; building {N_SHUFFLES} dinucleotide shuffles "
              f"per promoter ...", flush=True)
        null_hits = shuffle_null(seqs, motifs, MC.DEFAULT_THRESHOLD,
                                 cache=shuffle_cache)
        null = null_hits.sum(axis=1)                 # (n_rep x n_motifs) counts
        exp = null.mean(axis=0)
        # Empirical one-sided p with the standard +1 correction.
        p_shuffle = (1 + (null >= k_obs[None, :]).sum(axis=0)) / (1 + N_SHUFFLES)

        # Unfloored null from the same shuffles (see poisson_binomial_sf).
        p_gene = (null_hits.sum(axis=0) + 0.5) / (N_SHUFFLES + 1)   # Jeffreys
        p_pbinom = poisson_binomial_sf(p_gene, k_obs)

        # Fisher against real promoters.
        if len(bg_seqs):
            bg_hits = (bg_mat >= MC.DEFAULT_THRESHOLD).sum(axis=0)
            N_bg = len(bg_seqs)
            p_fisher = np.array([
                stats.fisher_exact([[int(k_obs[j]), n - int(k_obs[j])],
                                    [int(bg_hits[j]), N_bg - int(bg_hits[j])]],
                                   alternative="greater")[1]
                for j in range(len(motif_names))])
        else:
            bg_hits = np.zeros(len(motif_names), dtype=int)
            N_bg = 0
            p_fisher = np.full(len(motif_names), np.nan)

        adj_shuffle = benjamini_hochberg(p_shuffle)
        adj_pbinom = benjamini_hochberg(p_pbinom)
        adj_fisher = benjamini_hochberg(p_fisher)

        for j, m in enumerate(motif_names):
            enrich_rows.append({
                "set_id": set_id, "motif": m, "tf": RD.tf_of(m),
                "n_genes_in_set": n,
                "n_genes_with_hit": int(k_obs[j]),
                "frac_genes_with_hit": round(float(k_obs[j]) / n, 4),
                "shuffle_expected_hits": round(float(exp[j]), 3),
                "shuffle_p_raw": float(p_shuffle[j]),
                "shuffle_p_adj_BH": float(adj_shuffle[j]),
                "poisson_binomial_p_raw": float(p_pbinom[j]),
                "poisson_binomial_p_adj_BH": float(adj_pbinom[j]),
                "significant_poisson_binomial": bool(adj_pbinom[j] < ALPHA),
                "background_promoters_n": N_bg,
                "background_promoters_with_hit": int(bg_hits[j]),
                "background_hit_fraction": round(float(bg_hits[j]) / N_bg, 4) if N_bg else float("nan"),
                "promoter_p_raw": float(p_fisher[j]),
                "promoter_p_adj_BH": float(adj_fisher[j]),
                "bh_family_size": len(motif_names),
                "significant_shuffle": bool(adj_shuffle[j] < ALPHA),
                "significant_promoter": bool(adj_fisher[j] < ALPHA) if N_bg else False,
                "genes_with_hit": ";".join(g for i, g in enumerate(genes_sorted)
                                           if hits[i, j]),
            })
        n_sig_s = int((adj_shuffle < ALPHA).sum())
        n_sig_p = int((adj_fisher < ALPHA).sum()) if N_bg else 0
        n_sig_pb = int((adj_pbinom < ALPHA).sum())
        print(f"  motifs tested {len(motif_names)}; BH<{ALPHA}: "
              f"empirical-shuffle {n_sig_s}, Poisson-binomial {n_sig_pb}, "
              f"promoter-background {n_sig_p}")

        # Per-gene contribution and leave-one-gene-out, for every tested motif
        # that is significant under either background.
        sig_idx = np.where((adj_shuffle < ALPHA) | (adj_pbinom < ALPHA) |
                           ((adj_fisher < ALPHA) if N_bg else False))[0]
        for j in sig_idx:
            for i, g in enumerate(genes_sorted):
                if not hits[i, j]:
                    continue
                keep = [x for x in range(n) if x != i]
                k_loo = int(hits[np.array(keep), j].sum()) if keep else 0
                # Recount the null over the retained genes only - never a
                # rescaled aggregate, which would have the wrong shape.
                null_loo = null_hits[:, keep, j].sum(axis=1) if keep                     else np.zeros(N_SHUFFLES, dtype=int)
                p_loo = (1 + int((null_loo >= k_loo).sum())) / (1 + N_SHUFFLES)
                contrib_rows.append({
                    "set_id": set_id, "motif": motif_names[j],
                    "tf": RD.tf_of(motif_names[j]), "gene": g,
                    "n_genes_with_hit": int(k_obs[j]),
                    "k_without_this_gene": k_loo,
                    "shuffle_p_without_this_gene": p_loo,
                    "still_significant_without_this_gene": bool(p_loo < ALPHA),
                })

    enrich = pd.DataFrame(enrich_rows)
    enrich.sort_values(["set_id", "shuffle_p_adj_BH", "motif"]).to_csv(
        OUT / "motif_enrichment_results.tsv", sep="\t", index=False)
    pd.DataFrame(contrib_rows).to_csv(OUT / "motif_gene_contributions.tsv",
                                      sep="\t", index=False)

    # ------------------------------------------------------- redundancy -----
    # Clustered over the motifs that are significant anywhere, plus every motif
    # the manuscript named, so the report can say whether those are independent.
    named = {"NR1H4", "PPARA", "VDR", "HIF1A"}
    interesting = set(enrich.loc[enrich.significant_shuffle | enrich.significant_promoter,
                                 "motif"]) if len(enrich) else set()
    interesting |= {m for m in motif_names if RD.tf_of(m) in named}
    sub = {m: motifs[m] for m in sorted(interesting)}
    print(f"\nclustering {len(sub)} motifs (significant anywhere, plus the "
          f"manuscript's named factors) by PWM similarity ...", flush=True)
    clusters = RD.cluster_by_similarity(sub) if sub else {}
    pd.DataFrame(RD.summarise_clusters(sub, clusters)).to_csv(
        OUT / "motif_redundancy_clusters.tsv", sep="\t", index=False)

    # ------------------------------------------------------- sensitivity ----
    sens_rows = []
    for set_id in TESTED_SETS:
        seqs, mat = observed[set_id]
        if not seqs:
            continue
        for thr in MC.THRESHOLD_SWEEP:
            hits = (mat >= thr)
            sens_rows.append({"set_id": set_id, "variant": "threshold",
                              "value": thr, "n_genes": len(seqs),
                              "n_motifs_hit_in_any_gene": int(hits.any(axis=0).sum()),
                              "mean_motifs_per_gene": round(float(hits.sum(axis=1).mean()), 1),
                              "pct_database_per_gene": round(
                                  100 * float(hits.sum(axis=1).mean()) / len(motif_names), 1)})
    # Window and transcript-TSS variants, for B1.
    for label, kwargs in (("window_-1000/+100", dict(upstream=1000, downstream=100)),
                          ("window_-500/+500", dict(upstream=500, downstream=500)),
                          ("transcript_tss", dict(level="transcript"))):
        seqs, _iv, _un, _unc = load_sequences(sets["B1_stability_60"], **kwargs)
        if not seqs:
            sens_rows.append({"set_id": "B1_stability_60", "variant": label,
                              "value": "", "n_genes": 0,
                              "n_motifs_hit_in_any_gene": 0,
                              "mean_motifs_per_gene": float("nan"),
                              "pct_database_per_gene": float("nan")})
            continue
        m2 = score_sequences(seqs, motifs, label, store)
        hits = m2 >= MC.DEFAULT_THRESHOLD
        sens_rows.append({"set_id": "B1_stability_60", "variant": label,
                          "value": MC.DEFAULT_THRESHOLD, "n_genes": len(seqs),
                          "n_motifs_hit_in_any_gene": int(hits.any(axis=0).sum()),
                          "mean_motifs_per_gene": round(float(hits.sum(axis=1).mean()), 1),
                          "pct_database_per_gene": round(
                              100 * float(hits.sum(axis=1).mean()) / len(motif_names), 1)})
    pd.DataFrame(sens_rows).to_csv(OUT / "motif_sensitivity_summary.tsv",
                                   sep="\t", index=False)

    # --------------------------------------------------- lncRNA descriptive -
    lnc_seqs, lnc_iv, lnc_un, lnc_unc = load_sequences(sets["C_lncRNA"])
    lnc_rows = []
    for gene in sorted(sets["C_lncRNA"]):
        seq = lnc_seqs.get(gene)
        iv = lnc_iv.get(gene)
        if seq is None:
            lnc_rows.append({"gene": gene, "sequence_available": False,
                             "reason": "no GENCODE record" if gene in lnc_un
                             else "sequence not cached",
                             "n_motifs_above_0.85": "", "pct_of_database": "",
                             "n_motifs_at_score_1.0": "", "gc_fraction": "",
                             "formal_enrichment_tested": False,
                             "why_not_tested": "no sequence"})
            continue
        fr = MC.max_score_fractions(seq, motifs)
        vals = np.array([fr[m] for m in motif_names])
        lnc_rows.append({
            "gene": gene, "sequence_available": True, "reason": "",
            "locus": f"{iv.chrom}:{iv.start}-{iv.end}", "strand": iv.strand,
            "tss": iv.tss, "tss_source": iv.tss_source,
            "sequence_length_bp": len(seq),
            "gc_fraction": round(MC.gc_fraction(seq), 4),
            "n_motifs_above_0.85": int((vals >= 0.85).sum()),
            "pct_of_database": round(100 * float((vals >= 0.85).mean()), 1),
            "n_motifs_at_score_1.0": int((vals >= 0.9995).sum()),
            "formal_enrichment_tested": False,
            "why_not_tested": "descriptive track only: 7 candidates, "
                              "inconsistent annotation, and motif saturation "
                              "makes a per-sequence scan uninformative "
                              "(docs/stage9_motif_audit.md section 4.2)",
        })
    pd.DataFrame(lnc_rows).to_csv(OUT / "lncrna_motif_descriptive.tsv",
                                  sep="\t", index=False)

    # ------------------------------------------------------------ summary ---
    summary = {
        "motifs_in_database": len(motifs),
        "shuffle_replicates": N_SHUFFLES,
        "min_attainable_empirical_p": 1 / (1 + N_SHUFFLES),
        "primary_threshold": MC.DEFAULT_THRESHOLD,
        "primary_window": f"-{PS.UPSTREAM}/+{PS.DOWNSTREAM}",
        "bh_family_size_per_set": len(motif_names),
        "sets": {s: len(g) for s, g in sets.items()},
        "sequences_available": {s: len(observed[s][0]) for s in observed},
        "real_promoter_background_n": len(bg_seqs),
        "significant_shuffle": (enrich.groupby("set_id").significant_shuffle.sum()
                                .to_dict() if len(enrich) else {}),
        "significant_poisson_binomial": (
            enrich.groupby("set_id").significant_poisson_binomial.sum().to_dict()
            if len(enrich) else {}),
        "empirical_p_floor": 1 / (N_SHUFFLES + 1),
        "empirical_p_floor_note": (
            "With R=50 the empirical p cannot fall below 1/51=0.0196, so with a "
            "769-motif BH family no motif could reach BH<0.05 on that statistic "
            "alone. The Poisson-binomial column is the unfloored test."),
        "significant_promoter_background": (
            enrich.groupby("set_id").significant_promoter.sum().to_dict()
            if len(enrich) else {}),
        "elapsed_seconds": round(time.time() - t_start, 1),
    }
    (OUT / "stage9_summary.json").write_text(json.dumps(summary, indent=2,
                                                        default=str),
                                             encoding="utf-8")
    print(f"\n{'=' * 74}")
    print(json.dumps(summary["significant_shuffle"], indent=2))
    print(json.dumps(summary["significant_promoter_background"], indent=2))
    print(f"elapsed {summary['elapsed_seconds']}s  ->  {OUT}")


if __name__ == "__main__":
    main()
