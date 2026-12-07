#!/usr/bin/env python3
"""
gene_sets_stage9.py — the Stage 9 motif-analysis input sets.

ALL SETS ARE DEFINED HERE, BEFORE ANY MOTIF RESULT IS SEEN, and they reuse
Stage 8's `scripts/enrichment/gene_sets.py` unchanged so the two stages cannot
drift. The counts they must honour, from Stage 7/8:

  * Stage 7's class holds **82 (gene, method, model) rows** spanning
    **60 distinct protein-coding genes**. The 82 are never treated as 82 genes.
  * **3** of the 60 are moderately stable under all four DE methods.
  * **45** are moderately stable under exactly one method.
  * The Stage 8 granule cluster rests on **9** of the 60, two of which
    (CAMP, MMP8) are shared with the Stage 7 PC-B positive control.

The granule set is carried with and without CAMP/MMP8 because Phase F requires
testing whether any motif signal depends on exactly those two genes - and
because the Stage 8 enrichment is **not** an independent replication, so nothing
built on it here may be described as confirming it.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "enrichment"))

import gene_sets as G8  # noqa: E402

RESULTS = Path("results/revised")
STAGE8 = RESULTS / "stage8"
ANNOTATION = RESULTS / "annotation"

#: The nine genes the original motif analysis actually scanned, in the order
#: they appear in data/reference/motif_gene_coords.json. Note this is NOT the
#: manuscript's candidate table: it adds LINC01160 and omits H2AFY and
#: ENSG00000261799 (docs/stage9_motif_audit.md section 4.3.1).
TRACK_A_GENES = ["EPHA2", "GABPB1-AS1", "LAS1L", "LINC01160", "LINC02044",
                 "SIGLEC17P", "TM9SF4", "TPCN1", "ZBED3"]

#: The Stage 8 granule cluster, and the two genes it shares with PC-B.
GRANULE_GENES = ["CAMP", "CD93", "CHIT1", "CRISP3", "DIAPH1", "MMP8", "RETN",
                 "SRP14", "STING1"]
PC_B_OVERLAP = ["CAMP", "MMP8"]

#: Stage 8's lncRNA candidates. ZBED3 is protein-coding and is deliberately
#: excluded from the lncRNA track.
TRACK_C_GENES = ["BAIAP2-DT", "GABPB1-AS1", "LINC00963", "TAPT1-AS1", "SNHG19",
                 "LINC02044", "SIGLEC17P"]


def stability_subsets() -> dict[str, list[str]]:
    """Stage 7 protein-coding stability classes, as distinct genes.

    Uses the exact Stage 7 definitions via Stage 8's loader: `model=unadj`,
    `track=protein_coding`, and the `stability_class` column the Stage 7
    classifier wrote.
    """
    cls = G8.load_stability_classification()
    u = cls[cls.track.eq("protein_coding") & cls.model.eq(G8.PRIMARY_MODEL)]

    mod = u[u.stability_class.eq("moderately stable")]
    n_methods = mod.groupby("canonical_id").method.nunique()

    return {
        "B1_stability_60": sorted(set(mod.canonical_id)),
        "B2_all_four_methods": sorted(n_methods[n_methods == 4].index),
        "B2b_single_method": sorted(n_methods[n_methods == 1].index),
        "B3_cohort_dependent": sorted(
            set(u[u.stability_class.eq("cohort-dependent")].canonical_id)),
    }


def build_all_sets() -> dict[str, list[str]]:
    """Every Stage 9 input set, keyed by a stable identifier."""
    sets = stability_subsets()
    sets["B4_granule_9"] = sorted(GRANULE_GENES)
    sets["B4b_granule_minus_PCB"] = sorted(set(GRANULE_GENES) - set(PC_B_OVERLAP))
    sets["C_lncRNA"] = sorted(TRACK_C_GENES)
    return sets


def set_provenance() -> pd.DataFrame:
    """One row per input set: what it is, where it came from, and its size."""
    sets = build_all_sets()
    desc = {
        "B1_stability_60": "Stage 7 protein-coding 'moderately stable' (unadj), "
                           "de-duplicated to distinct genes; 82 (gene,method,model) rows",
        "B2_all_four_methods": "subset of B1 moderately stable under all four DE methods",
        "B2b_single_method": "subset of B1 moderately stable under exactly one method",
        "B3_cohort_dependent": "Stage 7 protein-coding 'cohort-dependent' (unadj), "
                               "distinct genes; 31 rows",
        "B4_granule_9": "the Stage 8 neutrophil/secretory-granule cluster genes",
        "B4b_granule_minus_PCB": "B4 minus CAMP and MMP8, the two genes shared "
                                 "with the Stage 7 PC-B positive control",
        "C_lncRNA": "Stage 8 lncRNA candidates (descriptive track; ZBED3 excluded "
                    "because it is protein-coding)",
    }
    rows = [{"set_id": "A_original_9", "n_genes": len(TRACK_A_GENES),
             "source": "data/reference/motif_gene_coords.json",
             "description": "the nine genes the original motif analysis scanned",
             "genes": ";".join(TRACK_A_GENES)}]
    for sid, genes in sets.items():
        rows.append({"set_id": sid, "n_genes": len(genes),
                     "source": "results/revised/stage7/stability_classification.csv.gz"
                     if sid.startswith("B1") or sid.startswith("B2")
                     or sid.startswith("B3")
                     else "docs/stage8_enrichment_report.md",
                     "description": desc.get(sid, ""),
                     "genes": ";".join(genes)})
    return pd.DataFrame(rows)


def background_gene_pool(exclude: set[str], n: int, seed: int) -> list[str]:
    """A deterministic sample of protein-coding genes for the real-promoter background.

    Drawn from the Stage 6 eligible universe (B1 of Stage 8: the 13,220
    protein-coding genes measurable in these cohorts), NOT from all of GENCODE.
    A background of genes that were never measurable in whole blood would make
    the observed set trivially distinguishable - the same error Stage 8
    quantified for its own enrichment background.
    """
    meta_a = G8.load_meta_a()
    universe = sorted(G8.build_backgrounds(meta_a)["B1"].genes - set(exclude))
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(universe), size=min(n, len(universe)), replace=False)
    return sorted(universe[i] for i in idx)
