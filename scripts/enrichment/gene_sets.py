#!/usr/bin/env python3
"""
gene_sets.py — construct the four Stage 8 enrichment inputs and the four
background universes, with full identifier accounting.

THE CENTRAL FACT THIS MODULE ENCODES. Stage 7's stability classifier is keyed on
(gene, method, model). Its reported "82 moderately stable protein-coding genes"
is therefore a count of ROWS: 82 rows spanning 60 distinct genes, because a gene
that qualifies under three DE methods contributes three rows. An enrichment
input must be a set of biological genes, so the per-method duplication is
collapsed here - and both numbers are carried forward together so neither can be
quoted without the other. Nothing is added to, or removed from, the Stage 7
class: see docs/stage8_design.md §0.1.

WHAT IT DOES NOT DO. It does not re-derive significance, re-run leave-one-out,
or re-harmonise identifiers. The Stage 6/7 `canonical_id` column is already the
output of `scripts/lib/gene_identity.py`; this module verifies that namespace
against HGNC and reports what it finds, rather than quietly re-mapping it.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import pandas as pd

RESULTS = Path("results/revised")
STAGE7 = RESULTS / "stage7"
META = RESULTS / "meta_analysis"
ANNOTATION = RESULTS / "annotation"

#: The model whose results Stage 6/7 treat as primary.
PRIMARY_MODEL = "unadj"
#: Significance column and threshold, exactly as scripts/stage7/leave_one_out.py.
SIG_COLUMN = "padj_fe_stratum"
ALPHA = 0.05

#: The manuscript's own candidate table, re-used verbatim from Stage 6 so the
#: two stages cannot drift apart.
ORIGINAL_CANDIDATES = ["EPHA2", "TPCN1", "ZBED3", "LAS1L", "TM9SF4",
                       "GABPB1-AS1", "LINC02044", "ENSG00000261799",
                       "SIGLEC17P", "H2AFY"]


@dataclass
class GeneSet:
    """One enrichment input, with the accounting needed to report it honestly."""

    set_id: str
    label: str
    genes: set[str]
    #: rows in the source table, before collapsing per-method duplication
    n_source_rows: int
    #: per-gene provenance (which methods, which stability class, etc.)
    detail: pd.DataFrame
    note: str = ""

    @property
    def n_genes(self) -> int:
        return len(self.genes)


# --------------------------------------------------------------------------- #
# Inputs
# --------------------------------------------------------------------------- #
def load_stability_classification() -> pd.DataFrame:
    return pd.read_csv(STAGE7 / "stability_classification.csv.gz")


def build_s1_stability_filtered(cls: pd.DataFrame | None = None) -> GeneSet:
    """S1 (primary): protein-coding, unadjusted, 'moderately stable'.

    82 (gene x method) rows -> 60 distinct genes.
    """
    cls = load_stability_classification() if cls is None else cls
    rows = cls[cls.track.eq("protein_coding")
               & cls.model.eq(PRIMARY_MODEL)
               & cls.stability_class.eq("moderately stable")]

    detail = (rows.groupby("canonical_id")
              .agg(n_methods=("method", "nunique"),
                   methods=("method", lambda s: ";".join(sorted(s))),
                   min_padj_full=("padj_full", "min"),
                   max_n_loo_significant=("n_loo_significant", "max"),
                   min_n_loo_significant=("n_loo_significant", "min"),
                   k_full_max=("k_full", "max"),
                   fe_log2FC_at_min_padj=("fe_log2FC_full",
                                          lambda s: s.loc[s.abs().idxmax()]
                                          if len(s) else float("nan")),
                   most_influential_cohorts=("most_influential_cohort",
                                             lambda s: ";".join(sorted(set(s)))))
              .reset_index()
              .sort_values(["n_methods", "min_padj_full"], ascending=[False, True])
              .reset_index(drop=True))

    # How the same genes are classified under the methods where they did NOT
    # qualify - the honest counterweight to a union-over-methods set.
    same = cls[cls.track.eq("protein_coding") & cls.model.eq(PRIMARY_MODEL)
               & cls.canonical_id.isin(set(rows.canonical_id))
               & ~cls.stability_class.eq("moderately stable")]
    other = same.stability_class.value_counts().to_dict()

    note = (f"{len(rows)} (gene x method) rows -> {rows.canonical_id.nunique()} "
            f"distinct genes. Under the methods where each gene did not qualify, "
            f"the same genes are classified: {other}. "
            f"Moderately stable under all four methods: "
            f"{int((detail.n_methods == 4).sum())}; under exactly one: "
            f"{int((detail.n_methods == 1).sum())}.")

    return GeneSet("S1", "stability-filtered exploratory set (protein-coding)",
                   set(rows.canonical_id), len(rows), detail, note)


def build_s2_stage6_significant(meta_a: pd.DataFrame) -> GeneSet:
    """S2: Stage 6 Track A genes significant under the published rule."""
    rows = meta_a[meta_a.model.eq(PRIMARY_MODEL) & (meta_a[SIG_COLUMN] < ALPHA)]
    detail = (rows.groupby("canonical_id")
              .agg(n_methods=("method", "nunique"),
                   methods=("method", lambda s: ";".join(sorted(s))),
                   min_padj=(SIG_COLUMN, "min"),
                   k=("n_cohorts_contributing", "max"),
                   concordance=("concordance", "max"))
              .reset_index().sort_values("min_padj").reset_index(drop=True))
    note = (f"{len(rows)} (gene x method) rows -> {rows.canonical_id.nunique()} "
            f"distinct genes at {SIG_COLUMN} < {ALPHA}, model={PRIMARY_MODEL}. "
            f"None of these is leave-one-cohort-out validated.")
    return GeneSet("S2", "Stage 6 meta-analysis significant (protein-coding)",
                   set(rows.canonical_id), len(rows), detail, note)


def build_s3_original_candidates() -> GeneSet:
    """S3: the 10 original manuscript candidates, after harmonisation."""
    disp = pd.read_csv(META / "candidate_disposition.csv")
    missing = set(ORIGINAL_CANDIDATES) - set(disp.original_candidate)
    if missing:
        raise AssertionError(f"candidate_disposition.csv is missing {sorted(missing)}")

    sym = pd.read_csv(ANNOTATION / "symbol_annotation_v44.csv.gz")
    coarse = dict(zip(sym.gene_symbol, sym.coarse_class))

    detail = disp[["original_candidate", "original_rank", "original_biotype",
                   "canonical_id", "mapping_status", "cohorts_measuring",
                   "disposition"]].copy()
    detail["coarse_class_v44"] = detail.canonical_id.map(coarse)
    detail["testable_in_coding_ora"] = detail.coarse_class_v44.eq("protein_coding")

    genes = set(detail.loc[detail.testable_in_coding_ora, "canonical_id"].dropna())
    note = (f"{len(detail)} original candidates; {len(genes)} are protein-coding "
            f"in GENCODE v44 and so testable against a protein-coding "
            f"background. The remainder are reported in the lncRNA and "
            f"candidate-disposition tables, never dropped.")
    return GeneSet("S3", "original manuscript candidates (harmonised)",
                   genes, len(detail), detail, note)


def build_s4_positive_controls() -> list[GeneSet]:
    """S4: Stage 7's positive controls, one GeneSet per control tier.

    These are a check on the enrichment machinery - a set defined by a
    biological function should recover that function - not a T2D result.
    """
    pc = pd.read_csv(STAGE7 / "positive_control_selection.csv")
    out: list[GeneSet] = []
    for cset, rows in pc.groupby("control_set"):
        detail = rows[["control_set", "tier", "gene", "current_symbol", "biotype",
                       "coarse_class", "measurable_n_whole_blood",
                       "expected_direction"]].reset_index(drop=True)
        genes = set(rows.current_symbol.dropna())
        n_coding = int(rows.coarse_class.eq("protein_coding").sum())
        note = (f"{len(rows)} genes, {n_coding} protein-coding. Machinery check "
                f"only; not evidence about T2D.")
        out.append(GeneSet(f"S4:{cset}", f"positive control {cset}", genes,
                           len(rows), detail, note))
    # The combined PC-T tier spans both sex directions; also expose PC-B alone,
    # which is the only tier with a published whole-blood T2D association.
    return out


# --------------------------------------------------------------------------- #
# Backgrounds
# --------------------------------------------------------------------------- #
@dataclass
class Background:
    bg_id: str
    label: str
    genes: set[str]
    rationale: str

    @property
    def n_genes(self) -> int:
        return len(self.genes)


def load_meta_a() -> pd.DataFrame:
    return pd.read_csv(META / "meta_A_protein_coding.csv.gz")


def build_backgrounds(meta_a: pd.DataFrame) -> dict[str, Background]:
    """B1-B4, exactly as fixed in docs/stage8_design.md §2."""
    unadj = meta_a[meta_a.model.eq(PRIMARY_MODEL)]

    b1 = set(unadj.canonical_id)

    per_method = {m: set(d.canonical_id) for m, d in unadj.groupby("method")}
    b2 = set.intersection(*per_method.values()) if per_method else set()

    sym = pd.read_csv(ANNOTATION / "symbol_annotation_v44.csv.gz")
    b4 = set(sym.loc[sym.coarse_class.eq("protein_coding"), "gene_symbol"].dropna())

    out = {
        "B1": Background(
            "B1", "Stage 6 Track A eligible (unadj, k>=3), any method", b1,
            "The genes that could actually have been selected by the analysis "
            "that produced S1 and S2. Primary background."),
        "B2": Background(
            "B2", "four-method intersection", b2,
            "Genes with a result under all four DE methods. Sensitivity: "
            "removes the welch_t-only margin of B1."),
        "B4": Background(
            "B4", "all GENCODE v44 protein-coding symbols", b4,
            "Deliberately the wrong background, run to quantify the distortion "
            "a whole-genome universe introduces. Never primary."),
    }
    for m, g in sorted(per_method.items()):
        out[f"B3:{m}"] = Background(
            f"B3:{m}", f"method-matched universe ({m})", g,
            f"The {m} universe alone, for method-matched sensitivity.")
    return out


def stage6_ranking(meta_a: pd.DataFrame, method: str = "welch_t") -> pd.Series:
    """Gene-indexed Stage 6 fixed-effect z, for the rank-based complement."""
    d = meta_a[meta_a.model.eq(PRIMARY_MODEL) & meta_a.method.eq(method)]
    return d.set_index("canonical_id").fe_z.astype(float)


# --------------------------------------------------------------------------- #
# Identifier verification
# --------------------------------------------------------------------------- #
def verify_identifiers(genes: set[str], bridge, label: str) -> pd.DataFrame:
    """Classify every input identifier against HGNC. Nothing is re-mapped here.

    `current_symbol`     already an approved HGNC symbol
    `legacy_symbol`      an unambiguous previous/alias symbol (reported, with
                         the current symbol it would resolve to)
    `ensembl_id`         an ENSG accession, i.e. an unnamed locus
    `unrecognised`       matches no HGNC record
    """
    rows = []
    for g in sorted(genes):
        if g in bridge.current_symbols:
            status, resolved = "current_symbol", g
        elif str(g).startswith("ENSG"):
            status, resolved = "ensembl_id", g
        elif bridge.normalise_symbol(g):
            status, resolved = "legacy_symbol", bridge.normalise_symbol(g)
        else:
            status, resolved = "unrecognised", None
        rows.append({"gene_set": label, "identifier": g,
                     "hgnc_status": status, "resolves_to": resolved})
    return pd.DataFrame(rows)
