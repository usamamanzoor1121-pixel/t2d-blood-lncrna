#!/usr/bin/env python3
"""
fetch_promoters.py — the only networked step of Stage 9.

Builds every promoter interval Tracks B, C and D need from the **committed**
GENCODE v44 GTF, then fetches each one's sequence from Ensembl REST into
`results/revised/stage9/sequence_cache/`. Everything downstream reads the cache
and runs offline, so the analysis is reproducible without network once this has
succeeded.

WHY A SEPARATE SCRIPT. WSL has no working DNS on this machine (deviation B28),
so this runs under the Windows interpreter while the analysis runs in the WSL
venv. Ensembl REST is also unreliable here - it cost the original run three of
nine genes - so every fetch retries with backoff, every outcome is recorded, and
a failure is reported rather than filled in from elsewhere.

    C:\\Python314\\python.exe scripts\\motif\\fetch_promoters.py

Re-running is cheap and safe: cached intervals are skipped.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "enrichment"))

import promoter_sequences as PS  # noqa: E402
import gene_sets_stage9 as GS  # noqa: E402

OUT = Path("results/revised/stage9")
#: Cap on the real-promoter background. The realised count is reported, never padded.
BACKGROUND_TARGET = 200
BACKGROUND_SEED = 20261113


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    sets = GS.build_all_sets()

    needed: dict[str, PS.Interval] = {}

    def add(iv: PS.Interval, label: str) -> None:
        needed.setdefault(f"{label}|{iv.gene}|{iv.cache_key}", iv)

    # --- Track B / C observed promoters, primary window, gene-level TSS ------
    for set_id, genes in sets.items():
        if not genes:
            continue
        ivs, unmapped = PS.gencode_intervals(set(genes), level="gene")
        for iv in ivs.values():
            add(iv, set_id)
        if unmapped:
            print(f"  {set_id}: {len(unmapped)} symbol(s) absent from GENCODE v44: "
                  f"{unmapped[:8]}")

    # --- Sensitivity: transcript-level TSS and alternative windows (B1 only) --
    b1 = set(sets["B1_stability_60"])
    ivs_tx, _ = PS.gencode_intervals(b1, level="transcript")
    for iv in ivs_tx.values():
        add(iv, "B1_transcript_tss")
    for up, down in PS.WINDOW_SWEEP[1:]:
        ivs_w, _ = PS.gencode_intervals(b1, level="gene", upstream=up, downstream=down)
        for iv in ivs_w.values():
            add(iv, f"B1_window_{up}_{down}")

    # --- Track D: real matched promoters -------------------------------------
    pool = GS.background_gene_pool(exclude=b1 | set(sets.get("C_lncRNA", [])),
                                  n=BACKGROUND_TARGET, seed=BACKGROUND_SEED)
    ivs_bg, bg_unmapped = PS.gencode_intervals(set(pool), level="gene")
    for iv in ivs_bg.values():
        add(iv, "D_real_promoter_background")
    print(f"  background pool: {len(pool)} requested, {len(ivs_bg)} with "
          f"GENCODE coordinates")

    print(f"\n{len(needed)} distinct promoter intervals required")
    cached = sum(1 for iv in needed.values() if PS.read_cached(iv) is not None)
    print(f"{cached} already cached, {len(needed) - cached} to fetch\n")

    import requests
    sess = requests.Session()
    sess.headers["User-Agent"] = "t2d-blood-lncrna Stage 9 (academic research)"

    # Ensembl answers in 5-15 s here, so the order matters: the sets the report
    # depends on are fetched first and the sensitivity variants last, and a
    # wall-clock budget stops the run rather than letting it hang. Re-running
    # resumes, because cached intervals are skipped.
    priority = {"B4_granule_9": 0, "B4b_granule_minus_PCB": 1, "C_lncRNA": 2,
                "B2_all_four_methods": 3, "B1_stability_60": 4,
                "B3_cohort_dependent": 5, "D_real_promoter_background": 6}
    ordered = sorted(needed.items(),
                     key=lambda kv: (priority.get(kv[0].split("|")[0], 9),
                                     kv[0]))
    budget_s = float(sys.argv[1]) * 60 if len(sys.argv) > 1 else float("inf")
    t0 = time.time()

    rows, n_ok, n_fail, n_skipped = [], 0, 0, 0
    for i, (label, iv) in enumerate(ordered, start=1):
        if time.time() - t0 > budget_s and PS.read_cached(iv) is None:
            n_skipped += 1
            rows.append({"label": label.split("|")[0], "gene": iv.gene,
                         "region": iv.region, "tss": iv.tss,
                         "tss_source": iv.tss_source, "upstream": iv.upstream,
                         "downstream": iv.downstream,
                         "expected_length_bp": iv.length,
                         "status": "not attempted (time budget)",
                         "realised_length_bp": 0})
            continue
        seq, status = PS.fetch_interval(iv, sess, attempts=3, timeout=35)
        if seq is None:
            n_fail += 1
            print(f"  [{i}/{len(ordered)}] FAILED {iv.gene:<16} {iv.region:<28} {status}",
                  flush=True)
        else:
            n_ok += 1
            if status == "fetched":
                print(f"  [{i}/{len(ordered)}] {iv.gene:<16} ok "
                      f"({n_ok} done, {n_fail} failed, "
                      f"{(time.time()-t0)/60:.1f} min)", flush=True)
        rows.append({"label": label.split("|")[0], "gene": iv.gene,
                     "region": iv.region, "tss": iv.tss,
                     "tss_source": iv.tss_source, "upstream": iv.upstream,
                     "downstream": iv.downstream,
                     "expected_length_bp": iv.length,
                     "status": status,
                     "realised_length_bp": len(seq) if seq else 0})

    man = pd.DataFrame(rows).sort_values(["label", "gene"])
    man.to_csv(OUT / "sequence_fetch_manifest.tsv", sep="\t", index=False)

    print(f"\n{'=' * 70}")
    print(f"intervals: {len(needed)}   available: {n_ok}   "
          f"failed: {n_fail}   not attempted: {n_skipped}")
    print(man.groupby(["label"]).status.value_counts().to_string())
    if n_fail:
        print("\nFAILED (reported, never substituted):")
        print(man[man.status.str.startswith("failed")][
            ["label", "gene", "region", "status"]].to_string(index=False))
    print(f"\ncache -> {PS.CACHE}")
    print(f"manifest -> {OUT}/sequence_fetch_manifest.tsv")


if __name__ == "__main__":
    main()
