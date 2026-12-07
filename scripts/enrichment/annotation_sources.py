#!/usr/bin/env python3
"""
annotation_sources.py — parse the external functional-annotation resources into
one uniform shape: {term_id: set(current HGNC symbols)} plus a term metadata table.

WHY THIS IS HAND-WRITTEN. Stage 8 needs a *restricted* background universe (the
13,220 protein-coding genes that were actually eligible in the Stage 6
whole-blood meta-analysis, not all of GENCODE). Most off-the-shelf enrichment
packages either assume a whole-genome background or make substituting one
awkward and silent. The statistics here are a one-sided Fisher's exact test and
Benjamini-Hochberg - both already used elsewhere in this project - so the
dependency cost of a package is not justified by the arithmetic it would do.

WHAT IT DOES NOT DO. It never invents a mapping. Every identifier that cannot be
bridged to a current HGNC symbol is counted and listed (`unmapped`), never
dropped quietly and never guessed. Where an identifier is one-to-many, it is
treated as ambiguous and excluded, matching the rule
`scripts/lib/gene_identity.py` already established for cohort identifiers.

NAMESPACE. Everything is resolved to **current HGNC symbols**, because that is
the namespace of `canonical_id` in the Stage 6/7 tables this stage consumes.

DETERMINISM. All returned sets are built from sorted inputs and the loaders are
pure functions of (file bytes, arguments). Re-running gives identical output.
"""
from __future__ import annotations

import gzip
import re
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

REFERENCE_DIR = Path("data/reference")

#: GO namespace -> the aspect label used throughout Stage 8
GO_NAMESPACE_TO_ASPECT = {
    "biological_process": "BP",
    "molecular_function": "MF",
    "cellular_component": "CC",
}
#: GAF column 9 -> aspect
GAF_ASPECT_TO_ASPECT = {"P": "BP", "F": "MF", "C": "CC"}

#: Evidence codes excluded outright. ND means "no biological data available" -
#: it is an explicit statement that nothing is known, not an annotation.
EXCLUDED_EVIDENCE = frozenset({"ND"})
#: Electronic/computational inference. Kept by default, excluded in the
#: sensitivity run, never silently dropped.
IEA_EVIDENCE = frozenset({"IEA"})

#: Relationship types traversed when propagating a gene to a term's ancestors.
#: Only is_a and part_of are true-path-rule safe for over-representation.
PROPAGATED_RELATIONS = ("is_a", "part_of")


# --------------------------------------------------------------------------- #
# HGNC identifier bridge
# --------------------------------------------------------------------------- #
@dataclass
class HgncBridge:
    """Authoritative symbol/entrez/uniprot bridges built from the HGNC complete set."""

    current_symbols: set[str] = field(default_factory=set)
    entrez_to_symbol: dict[str, str] = field(default_factory=dict)
    uniprot_to_symbol: dict[str, str] = field(default_factory=dict)
    #: deprecated or alias symbol -> current symbol, only where unambiguous
    legacy_to_symbol: dict[str, str] = field(default_factory=dict)
    #: identifiers deliberately NOT bridged because they resolve to >1 gene
    ambiguous_entrez: set[str] = field(default_factory=set)
    ambiguous_uniprot: set[str] = field(default_factory=set)
    ambiguous_legacy: set[str] = field(default_factory=set)

    def symbol_from_entrez(self, entrez: str) -> str | None:
        return self.entrez_to_symbol.get(str(entrez).strip())

    def symbol_from_uniprot(self, acc: str) -> str | None:
        return self.uniprot_to_symbol.get(str(acc).strip())

    def normalise_symbol(self, symbol: str) -> str | None:
        """Current symbol for `symbol`, or None if unknown/ambiguous."""
        s = str(symbol).strip()
        if s in self.current_symbols:
            return s
        return self.legacy_to_symbol.get(s)


def load_hgnc_bridge(path: Path | str = REFERENCE_DIR / "hgnc_complete_set.txt",
                     ) -> HgncBridge:
    """Build the HGNC bridges. Only `status == Approved` records are used."""
    df = pd.read_csv(path, sep="\t", dtype=str, low_memory=False)
    df = df[df.status.eq("Approved")]

    bridge = HgncBridge(current_symbols=set(df.symbol.dropna()))

    def _one_to_one(col: str, split: bool) -> tuple[dict[str, str], set[str]]:
        """Map foreign id -> symbol, keeping only ids that name exactly one gene."""
        seen: dict[str, set[str]] = defaultdict(set)
        for sym, raw in zip(df.symbol, df[col]):
            if not isinstance(raw, str) or not raw.strip():
                continue
            vals = [v.strip() for v in raw.split("|")] if split else [raw.strip()]
            for v in vals:
                if v:
                    seen[v].add(sym)
        mapping = {k: next(iter(v)) for k, v in seen.items() if len(v) == 1}
        ambiguous = {k for k, v in seen.items() if len(v) > 1}
        return mapping, ambiguous

    bridge.entrez_to_symbol, bridge.ambiguous_entrez = _one_to_one("entrez_id", False)
    bridge.uniprot_to_symbol, bridge.ambiguous_uniprot = _one_to_one("uniprot_ids", True)

    # Legacy symbols: previous and alias symbols, excluding anything that is
    # itself a current symbol for another gene (the vintage-collision rule).
    legacy: dict[str, set[str]] = defaultdict(set)
    for col in ("prev_symbol", "alias_symbol"):
        for sym, raw in zip(df.symbol, df[col]):
            if not isinstance(raw, str) or not raw.strip():
                continue
            for v in (x.strip() for x in raw.split("|")):
                if v and v not in bridge.current_symbols:
                    legacy[v].add(sym)
    bridge.legacy_to_symbol = {k: next(iter(v)) for k, v in legacy.items() if len(v) == 1}
    bridge.ambiguous_legacy = {k for k, v in legacy.items() if len(v) > 1}
    return bridge


# --------------------------------------------------------------------------- #
# Gene Ontology
# --------------------------------------------------------------------------- #
@dataclass
class GoOntology:
    """go-basic.obo as a graph, with memoised ancestor closures."""

    version: str
    name: dict[str, str] = field(default_factory=dict)
    aspect: dict[str, str] = field(default_factory=dict)
    parents: dict[str, set[str]] = field(default_factory=dict)
    alt_to_primary: dict[str, str] = field(default_factory=dict)
    obsolete: set[str] = field(default_factory=set)
    _ancestor_cache: dict[str, frozenset[str]] = field(default_factory=dict, repr=False)

    def primary_id(self, term: str) -> str | None:
        """Resolve alt_ids; return None for unknown or obsolete terms."""
        t = self.alt_to_primary.get(term, term)
        if t in self.obsolete or t not in self.aspect:
            return None
        return t

    def ancestors(self, term: str) -> frozenset[str]:
        """All is_a/part_of ancestors of `term`, excluding `term` itself.

        Iterative, so a pathological ontology depth cannot blow the stack, and
        cycle-safe, so a malformed file cannot hang the loader.
        """
        if term in self._ancestor_cache:
            return self._ancestor_cache[term]
        out: set[str] = set()
        stack = list(self.parents.get(term, ()))
        while stack:
            p = stack.pop()
            if p in out or p == term:
                continue
            out.add(p)
            cached = self._ancestor_cache.get(p)
            if cached is not None:
                out |= cached
            else:
                stack.extend(self.parents.get(p, ()))
        frozen = frozenset(out)
        self._ancestor_cache[term] = frozen
        return frozen


_ISA_RE = re.compile(r"^is_a:\s*(GO:\d+)")
_PARTOF_RE = re.compile(r"^relationship:\s*part_of\s+(GO:\d+)")


def load_go_ontology(path: Path | str = REFERENCE_DIR / "go-basic.obo") -> GoOntology:
    """Parse go-basic.obo. Only [Term] stanzas and is_a/part_of are read."""
    version = "unknown"
    name: dict[str, str] = {}
    aspect: dict[str, str] = {}
    parents: dict[str, set[str]] = {}
    alt_to_primary: dict[str, str] = {}
    obsolete: set[str] = set()

    cur: dict | None = None
    in_term = False

    def _flush(stanza: dict | None) -> None:
        if not stanza or "id" not in stanza:
            return
        tid = stanza["id"]
        if stanza.get("obsolete"):
            obsolete.add(tid)
            return
        ns = stanza.get("namespace")
        asp = GO_NAMESPACE_TO_ASPECT.get(ns) if ns else None
        if asp is None:
            return
        name[tid] = stanza.get("name", tid)
        aspect[tid] = asp
        parents[tid] = set(stanza.get("parents", ()))
        for alt in stanza.get("alt_ids", ()):
            alt_to_primary[alt] = tid

    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("data-version:"):
                version = line.split(":", 1)[1].strip()
                continue
            if line.startswith("["):
                _flush(cur)
                in_term = line.strip() == "[Term]"
                cur = {} if in_term else None
                continue
            if not in_term or cur is None or not line:
                continue
            if line.startswith("id: "):
                cur["id"] = line[4:].strip()
            elif line.startswith("name: "):
                cur["name"] = line[6:].strip()
            elif line.startswith("namespace: "):
                cur["namespace"] = line[11:].strip()
            elif line.startswith("is_obsolete: true"):
                cur["obsolete"] = True
            elif line.startswith("alt_id: "):
                cur.setdefault("alt_ids", []).append(line[8:].strip())
            else:
                m = _ISA_RE.match(line) or _PARTOF_RE.match(line)
                if m:
                    cur.setdefault("parents", []).append(m.group(1))
    _flush(cur)

    # Drop parent edges pointing at terms that were obsolete or out-of-aspect.
    for tid, ps in parents.items():
        parents[tid] = {p for p in ps if p in aspect and aspect[p] == aspect[tid]}

    return GoOntology(version=version, name=name, aspect=aspect, parents=parents,
                      alt_to_primary=alt_to_primary, obsolete=obsolete)


GAF_COLUMNS = ["db", "db_object_id", "db_object_symbol", "qualifier", "go_id",
               "db_reference", "evidence_code", "with_from", "aspect",
               "db_object_name", "synonym", "db_object_type", "taxon", "date",
               "assigned_by", "annotation_extension", "gene_product_form_id"]


def load_goa_human(path: Path | str = REFERENCE_DIR / "goa_human.gaf.gz",
                   ) -> tuple[pd.DataFrame, str]:
    """Read the human GAF. Returns (annotations, date-generated).

    Rows qualified `NOT` and rows with an excluded evidence code are removed
    here; the IEA decision is left to the caller so both runs share one parse.
    """
    generated = "unknown"
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith("!"):
                break
            if line.startswith("!date-generated:"):
                generated = line.split(":", 1)[1].strip()
                break

    df = pd.read_csv(path, sep="\t", comment="!", header=None, names=GAF_COLUMNS,
                     dtype=str, low_memory=False, quoting=3)
    df = df.dropna(subset=["go_id", "aspect", "evidence_code"])
    # A NOT qualifier asserts the gene is NOT associated with the term.
    not_qualified = df.qualifier.fillna("").str.contains(r"\bNOT\b", regex=True)
    df = df[~not_qualified]
    df = df[~df.evidence_code.isin(EXCLUDED_EVIDENCE)]
    df["aspect"] = df.aspect.map(GAF_ASPECT_TO_ASPECT)
    df = df.dropna(subset=["aspect"])
    return df.reset_index(drop=True), generated


def build_go_term_genes(
    annotations: pd.DataFrame,
    ontology: GoOntology,
    bridge: HgncBridge,
    exclude_iea: bool = False,
) -> tuple[dict[str, dict[str, set[str]]], pd.DataFrame, dict]:
    """Propagate GO annotations to current HGNC symbols, per aspect.

    Returns (term_genes[aspect][go_id] -> symbols, term_meta, mapping_stats).
    The bridge order is UniProt accession first (the GAF's own primary key),
    then the GAF symbol as a current HGNC symbol, then an unambiguous
    prev/alias record. Anything else is counted as unmapped.
    """
    ann = annotations if not exclude_iea else annotations[
        ~annotations.evidence_code.isin(IEA_EVIDENCE)]

    stats = defaultdict(int)
    stats["annotation_rows"] = len(ann)

    # Resolve each distinct (db_object_id, symbol) once rather than per row.
    pairs = ann[["db_object_id", "db_object_symbol"]].drop_duplicates()
    resolved: dict[tuple[str, str], str | None] = {}
    unmapped_ids: set[str] = set()
    for acc, sym in zip(pairs.db_object_id, pairs.db_object_symbol):
        target = bridge.symbol_from_uniprot(acc)
        how = "uniprot"
        if target is None:
            target = bridge.normalise_symbol(sym) if isinstance(sym, str) else None
            how = "symbol"
        if target is None:
            unmapped_ids.add(f"{acc}|{sym}")
            stats["unmapped_products"] += 1
        else:
            stats[f"mapped_via_{how}"] += 1
        resolved[(acc, sym)] = target

    term_genes: dict[str, dict[str, set[str]]] = {
        a: defaultdict(set) for a in ("BP", "MF", "CC")}
    dropped_terms: set[str] = set()

    for acc, sym, go_id, asp in zip(ann.db_object_id, ann.db_object_symbol,
                                    ann.go_id, ann.aspect):
        symbol = resolved.get((acc, sym))
        if symbol is None:
            continue
        primary = ontology.primary_id(go_id)
        if primary is None:
            dropped_terms.add(go_id)
            stats["annotations_on_obsolete_or_unknown_term"] += 1
            continue
        if ontology.aspect[primary] != asp:
            # GAF aspect disagrees with the ontology; trust the ontology and
            # record it rather than filing the gene under the wrong aspect.
            stats["aspect_disagreement"] += 1
            asp = ontology.aspect[primary]
        bucket = term_genes[asp]
        bucket[primary].add(symbol)
        for anc in ontology.ancestors(primary):
            bucket[anc].add(symbol)

    stats["unknown_or_obsolete_terms"] = len(dropped_terms)
    stats["unmapped_product_examples"] = ";".join(sorted(unmapped_ids)[:20])

    meta_rows = []
    for asp, bucket in term_genes.items():
        for go_id, genes in bucket.items():
            meta_rows.append({"term_id": go_id, "term_name": ontology.name.get(go_id, go_id),
                              "database": f"GO:{asp}", "aspect": asp,
                              "n_genes_annotated": len(genes)})
    meta = pd.DataFrame(meta_rows).sort_values(["database", "term_id"]).reset_index(drop=True)
    return ({a: dict(b) for a, b in term_genes.items()}, meta, dict(stats))


# --------------------------------------------------------------------------- #
# KEGG
# --------------------------------------------------------------------------- #
def load_kegg(bridge: HgncBridge,
              link_path: Path | str = REFERENCE_DIR / "kegg_pathway_hsa_link.tsv",
              list_path: Path | str = REFERENCE_DIR / "kegg_pathway_hsa_list.tsv",
              ) -> tuple[dict[str, set[str]], pd.DataFrame, dict]:
    """KEGG hsa pathways. `hsa:<entrez>` is bridged to a symbol via HGNC."""
    names: dict[str, str] = {}
    with open(list_path, "r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                # "Carbon metabolism - Homo sapiens (human)" -> drop the species suffix
                names[parts[0].strip()] = re.sub(r"\s*-\s*Homo sapiens \(human\)\s*$",
                                                 "", parts[1].strip())

    stats = defaultdict(int)
    term_genes: dict[str, set[str]] = defaultdict(set)
    unmapped: set[str] = set()
    with open(link_path, "r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            gene_raw, path_raw = parts[0].strip(), parts[1].strip()
            stats["link_rows"] += 1
            entrez = gene_raw.split(":", 1)[1] if ":" in gene_raw else gene_raw
            symbol = bridge.symbol_from_entrez(entrez)
            if symbol is None:
                unmapped.add(gene_raw)
                stats["unmapped_genes"] += 1
                continue
            pid = path_raw.split(":", 1)[1] if ":" in path_raw else path_raw
            term_genes[pid].add(symbol)

    stats["distinct_unmapped_genes"] = len(unmapped)
    stats["unmapped_gene_examples"] = ";".join(sorted(unmapped)[:20])
    meta = pd.DataFrame([{"term_id": pid, "term_name": names.get(pid, pid),
                          "database": "KEGG", "aspect": "KEGG",
                          "n_genes_annotated": len(g)}
                         for pid, g in term_genes.items()])
    meta = meta.sort_values("term_id").reset_index(drop=True)
    return dict(term_genes), meta, dict(stats)


# --------------------------------------------------------------------------- #
# Reactome
# --------------------------------------------------------------------------- #
def load_reactome(bridge: HgncBridge,
                  ncbi_path: Path | str = REFERENCE_DIR / "NCBI2Reactome_All_Levels.txt",
                  pathways_path: Path | str = REFERENCE_DIR / "ReactomePathways.txt",
                  species: str = "Homo sapiens",
                  ) -> tuple[dict[str, set[str]], pd.DataFrame, dict]:
    """Reactome pathways for one species, bridged from NCBI gene ids."""
    names: dict[str, str] = {}
    with open(pathways_path, "r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3 and parts[2].strip() == species:
                names[parts[0].strip()] = parts[1].strip()

    stats = defaultdict(int)
    term_genes: dict[str, set[str]] = defaultdict(set)
    evidence: dict[str, set[str]] = defaultdict(set)
    unmapped: set[str] = set()
    with open(ncbi_path, "r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6 or parts[5].strip() != species:
                continue
            stats["species_rows"] += 1
            symbol = bridge.symbol_from_entrez(parts[0].strip())
            if symbol is None:
                unmapped.add(parts[0].strip())
                stats["unmapped_genes"] += 1
                continue
            pid = parts[1].strip()
            term_genes[pid].add(symbol)
            evidence[pid].add(parts[4].strip())

    stats["distinct_unmapped_genes"] = len(unmapped)
    stats["unmapped_gene_examples"] = ";".join(sorted(unmapped)[:20])
    meta = pd.DataFrame([{"term_id": pid, "term_name": names.get(pid, pid),
                          "database": "Reactome", "aspect": "Reactome",
                          "n_genes_annotated": len(g),
                          # TAS = traceable author statement (curated),
                          # IEA = electronic inference. Reported, not filtered.
                          "evidence_codes": "|".join(sorted(evidence[pid]))}
                         for pid, g in term_genes.items()])
    meta = meta.sort_values("term_id").reset_index(drop=True)
    return dict(term_genes), meta, dict(stats)
