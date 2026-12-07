#!/usr/bin/env python3
"""
gene_identity.py — canonical gene identity for cross-cohort analysis.

WHY THIS EXISTS. The eight cohorts do not share a gene-identifier namespace.
Three are partly Ensembl-indexed; five use older HGNC symbol vintages. Keying a
meta-analysis on the raw string therefore splits one biological gene across two
rows with artificially low cohort coverage, and the concordance-discount score
then rewards exactly those genes (docs/decision_reports/meta_analysis_coverage_bias.md).

WHAT IT DOES NOT DO. It never merges two genes because their names look
similar. A rename happens only on an authoritative HGNC prev_symbol/alias_symbol
record or a GENCODE gene_id -> symbol record, and only under the collision rule
below.

THE COLLISION RULE, carried over from Stage 5 and non-negotiable. A deprecated
symbol is renamed only when its current counterpart is ABSENT from that cohort's
own measured set. Where both are present, the cohort's own quantification
treated them as two separate features, and merging them would alter measured
values. The first Stage 5 implementation did merge them, and inspecting what it
merged showed why that is wrong: it folded TTLL11-IT1 (an intronic transcript)
into its host gene TTLL11, USP12-AS2 into USP12-AS1, and BRWD1-IT2 into
BRWD1-AS1 - distinct non-coding transcripts at one locus. Two rounds of Stage 5
results were discarded over this.

The disclosed cost: a collided gene keeps its deprecated name in that cohort and
will not match the current symbol in another cohort. That is a missed match,
never a fabricated merge.

DETERMINISM. canonicalise() is a pure function of (identifier set, mapping
tables). It does not depend on input order, and resolving the same cohort twice
gives identical output (asserted in tests/test_stage6_meta.py).
"""
from __future__ import annotations

import csv
import gzip
from dataclasses import dataclass
from pathlib import Path

ANNOTATION_DIR = Path("results/revised/annotation")

# Pinned annotation provenance, recorded in every mapping row.
GENCODE_VERSION = "GENCODE v44"
HGNC_SOURCE = "HGNC complete set (genenames.org), fetched in Stage 3"

# Mapping statuses. Every analysed identifier gets exactly one.
ST_CURRENT = "current_symbol"                       # already a current symbol
ST_HARMONISED = "symbol_harmonised"                 # deprecated -> current
ST_COLLISION = "vintage_collision_kept_separate"    # both vintages measured here
ST_ENS_SYMBOL = "ensembl_to_symbol"                 # ENSG -> GENCODE symbol
ST_ENS_COLLISION = "ensembl_symbol_collision_kept_separate"
ST_UNNAMED = "unnamed_locus"                        # ENSG with no symbol
ST_AMBIGUOUS = "ambiguous_not_resolved"             # one-to-many, never guessed
ST_UNRESOLVED = "unresolved_symbol"                 # deprecated, no target found
ST_NOT_GENCODE = "not_in_gencode"                   # matchable, but no biotype

#: statuses whose rows carry no biotype and so cannot enter Track A or B
UNANNOTATED_STATUSES = frozenset({ST_NOT_GENCODE, ST_UNRESOLVED, ST_AMBIGUOUS})


@dataclass(frozen=True)
class Resolved:
    """One analysed identifier's canonical identity within one cohort."""
    original_id: str
    canonical_id: str
    canonical_symbol: str
    biotype: str
    coarse_class: str
    status: str
    evidence: str
    annotation_source: str


class GeneIdentity:
    """Canonicaliser built from the committed Stage 3 annotation outputs."""

    def __init__(self, annotation_dir: Path | str = ANNOTATION_DIR) -> None:
        d = Path(annotation_dir)
        self.ens_symbol: dict[str, str] = {}
        self.ens_biotype: dict[str, tuple[str, str]] = {}
        with gzip.open(d / "gene_annotation_v44.csv.gz", "rt") as fh:
            for r in csv.DictReader(fh):
                gid = r["gene_id"]
                self.ens_biotype[gid] = (r["gene_biotype"], r["coarse_class"])
                sym = (r["gene_symbol"] or "").strip()
                # A GENCODE record whose "symbol" is itself an ENSG accession is
                # an unnamed locus, not a named gene.
                if sym and not sym.startswith("ENSG"):
                    self.ens_symbol[gid] = sym

        self.symbol_biotype: dict[str, tuple[str, str]] = {}
        self.symbol_ambiguous_biotype: set[str] = set()
        with gzip.open(d / "symbol_annotation_v44.csv.gz", "rt") as fh:
            for r in csv.DictReader(fh):
                s = r["gene_symbol"]
                self.symbol_biotype[s] = (r["gene_biotype"], r["coarse_class"])
                if r.get("coarse_class_ambiguous") == "True":
                    self.symbol_ambiguous_biotype.add(s)

        self.harmonise: dict[str, str] = {}
        self.harmonise_via: dict[str, str] = {}
        self.ambiguous: dict[str, str] = {}
        self.unresolved: set[str] = set()
        with open(d / "symbol_harmonisation_map.csv", newline="") as fh:
            for r in csv.DictReader(fh):
                s = r["analysed_symbol"]
                st = r["resolution_status"]
                if st == "resolved":
                    self.harmonise[s] = r["current_symbol"]
                    self.harmonise_via[s] = r["resolved_via"]
                elif st == "ambiguous":
                    self.ambiguous[s] = r["candidate_targets"]
                else:
                    self.unresolved.add(s)

    # -- biotype lookup -------------------------------------------------------
    def _biotype_for(self, canonical: str, status: str) -> tuple[str, str]:
        if status in UNANNOTATED_STATUSES:
            return ("", "unannotated")
        if canonical.startswith("ENSG"):
            return self.ens_biotype.get(canonical, ("", "unannotated"))
        bt = self.symbol_biotype.get(canonical)
        if bt is None:
            return ("", "unannotated")
        return bt

    # -- the canonicaliser ----------------------------------------------------
    def canonicalise(self, identifiers) -> dict[str, Resolved]:
        """Resolve one cohort's analysed identifiers to canonical identities.

        `identifiers` is that cohort's complete measured set; the collision rule
        needs it, which is why resolution is per cohort rather than per gene.
        """
        ids = set(identifiers)
        out: dict[str, Resolved] = {}

        for gid in sorted(ids):                      # sorted => order-independent
            if gid.startswith("ENSG"):
                bare = gid.split(".")[0]             # tolerate a version suffix
                sym = self.ens_symbol.get(bare)
                if sym is None:
                    status, canonical, evidence = (
                        ST_UNNAMED, bare, "GENCODE record carries no gene symbol")
                elif sym in ids and sym != gid:
                    # The cohort measures the symbol separately: two features.
                    status, canonical = ST_ENS_COLLISION, bare
                    evidence = f"GENCODE symbol {sym} measured separately in this cohort"
                else:
                    status, canonical = ST_ENS_SYMBOL, sym
                    evidence = f"GENCODE gene_id {bare} -> {sym}"
                bt, cc = self._biotype_for(canonical, status)
                # Only a real rename carries a symbol; an unnamed or collided
                # locus stays a locus and must not be given one.
                canonical_symbol = canonical if status == ST_ENS_SYMBOL else ""
                out[gid] = Resolved(gid, canonical, canonical_symbol, bt, cc,
                                    status, evidence, GENCODE_VERSION)
                continue

            if gid in self.ambiguous:
                bt, cc = self._biotype_for(gid, ST_AMBIGUOUS)
                out[gid] = Resolved(
                    gid, gid, gid, bt, cc, ST_AMBIGUOUS,
                    f"one-to-many: {self.ambiguous[gid]}; never guessed", HGNC_SOURCE)
                continue

            if gid in self.unresolved:
                bt, cc = self._biotype_for(gid, ST_UNRESOLVED)
                out[gid] = Resolved(
                    gid, gid, gid, bt, cc, ST_UNRESOLVED,
                    "deprecated symbol with no current counterpart found", HGNC_SOURCE)
                continue

            target = self.harmonise.get(gid)
            if target is not None:
                if target in ids and target != gid:
                    status, canonical = ST_COLLISION, gid
                    evidence = (f"{gid} -> {target} blocked: both vintages measured "
                                f"separately in this cohort")
                else:
                    status, canonical = ST_HARMONISED, target
                    evidence = f"HGNC {self.harmonise_via.get(gid, 'record')}: {gid} -> {target}"
                bt, cc = self._biotype_for(canonical, status)
                out[gid] = Resolved(gid, canonical, canonical, bt, cc, status,
                                    evidence, HGNC_SOURCE)
                continue

            if gid in self.symbol_biotype:
                bt, cc = self._biotype_for(gid, ST_CURRENT)
                out[gid] = Resolved(gid, gid, gid, bt, cc, ST_CURRENT,
                                    "symbol present in GENCODE v44", GENCODE_VERSION)
            else:
                out[gid] = Resolved(gid, gid, gid, "", "unannotated", ST_NOT_GENCODE,
                                    "symbol absent from GENCODE v44; no biotype",
                                    GENCODE_VERSION)
        return out


def coarse_track(coarse_class: str) -> str:
    """Map a GENCODE coarse class onto an analysis track.

    Ambiguous multi-class labels (e.g. "lncRNA|protein_coding") are deliberately
    NOT forced into a track: assigning them would put a gene into the primary
    lncRNA track on a coin flip.
    """
    if coarse_class == "protein_coding":
        return "protein_coding"
    if coarse_class == "lncRNA":
        return "lncRNA"
    return "other"
