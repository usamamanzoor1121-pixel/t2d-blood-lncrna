#!/usr/bin/env python3
"""
promoter_sequences.py — promoter interval definition, TSS sources and the
sequence cache.

THE WINDOW RULE IS THE ORIGINAL'S, VERBATIM. `promoter_window` reproduces
`04_motif_analysis.py::fetch_promoter_sequence`'s arithmetic exactly, including
`max(1, ...)` clamping and the strand swap: for a plus-strand gene the window is
[TSS-2000, TSS+200]; for a minus-strand gene it is [TSS-200, TSS+2000] in
genomic coordinates, and Ensembl is asked for `strand=-1` so the returned
sequence is already reverse-complemented. Changing any of this would make Track
A a reconstruction rather than a reproduction.

TWO TSS SOURCES, KEPT DISTINCT.
  `ensembl`  - the gene-level bounds cached in motif_gene_coords.json. This is
               what the original used, despite the manuscript describing a
               "GENCODE-annotated TSS" (audit section 4.3.3).
  `gencode`  - parsed from the committed GENCODE v44 GTF, at gene level and at
               transcript level (MANE Select / Ensembl canonical where tagged).
               Used for Track B, and for the prespecified transcript-selection
               sensitivity analysis.

THE CACHE IS THE REPRODUCIBILITY BOUNDARY. Every fetched sequence is written to
`results/revised/stage9/sequence_cache/` keyed by its exact genomic interval, so
the analysis runs offline after one successful fetch and a re-run cannot quietly
pull different sequence. Ensembl REST is reachable but unreliable from this
machine - it cost the original run three of nine genes - so fetches retry with
backoff and a failure is reported, never silently skipped.
"""
from __future__ import annotations

import gzip
import re
import time
from dataclasses import dataclass
from pathlib import Path

REF = Path("data/reference")
STAGE9 = Path("results/revised/stage9")
CACHE = STAGE9 / "sequence_cache"
GTF = REF / "gencode.v44.annotation.gtf.gz"

#: The original promoter window. Not configurable for Track A.
UPSTREAM = 2000
DOWNSTREAM = 200
#: Pre-specified window sensitivity (docs/stage9_motif_audit.md section 7).
WINDOW_SWEEP = ((2000, 200), (1000, 100), (500, 500))

ENSEMBL_SEQ = "https://rest.ensembl.org/sequence/region/homo_sapiens"


@dataclass(frozen=True)
class Interval:
    """One promoter interval, carrying everything needed to re-fetch it."""

    gene: str
    chrom: str
    start: int           # genomic, 1-based inclusive
    end: int             # genomic, 1-based inclusive
    strand: int          # +1 / -1
    tss: int
    tss_source: str      # "ensembl_gene" | "gencode_gene" | "gencode_transcript:<id>"
    upstream: int
    downstream: int

    @property
    def region(self) -> str:
        return f"{self.chrom}:{self.start}-{self.end}:{self.strand}"

    @property
    def cache_key(self) -> str:
        return f"{self.chrom}_{self.start}_{self.end}_{self.strand}"

    @property
    def length(self) -> int:
        return self.end - self.start + 1


def promoter_window(start: int, end: int, strand: int,
                    upstream: int = UPSTREAM, downstream: int = DOWNSTREAM,
                    ) -> tuple[int, int, int]:
    """The original's window arithmetic, unchanged. Returns (tss, rstart, rend)."""
    if strand == 1:
        tss = start
        return tss, max(1, tss - upstream), tss + downstream
    tss = end
    return tss, max(1, tss - downstream), tss + upstream


def interval_from_record(gene: str, chrom: str, start: int, end: int, strand: int,
                         tss_source: str, upstream: int = UPSTREAM,
                         downstream: int = DOWNSTREAM) -> Interval:
    tss, rs, re_ = promoter_window(start, end, strand, upstream, downstream)
    return Interval(gene=gene, chrom=str(chrom), start=rs, end=re_, strand=strand,
                    tss=tss, tss_source=tss_source, upstream=upstream,
                    downstream=downstream)


# --------------------------------------------------------------------------- #
# Cache
# --------------------------------------------------------------------------- #
def cache_path(iv: Interval) -> Path:
    return CACHE / f"{iv.cache_key}.fa"


def read_cached(iv: Interval) -> str | None:
    p = cache_path(iv)
    if not p.exists():
        return None
    lines = p.read_text().strip().split("\n")
    seq = "".join(lines[1:]).upper()
    return seq or None


def write_cache(iv: Interval, seq: str) -> None:
    CACHE.mkdir(parents=True, exist_ok=True)
    cache_path(iv).write_text(f">{iv.region}\n{seq}\n", encoding="utf-8")


def seed_cache_from_original_fastas(coords: dict) -> list[str]:
    """Seed the cache with the three promoter FASTAs the original run saved.

    `data/reference/promoter_{GABPB1-AS1,SIGLEC17P,LINC02044}.fa` are the actual
    bytes scanned by `04b_motif_scan_remaining.py`. They are untracked
    (.gitignore line 10) but present on this machine, and using them makes
    Track A a reproduction from original bytes for those three genes rather
    than a re-fetch.
    """
    seeded = []
    for gene in ("GABPB1-AS1", "SIGLEC17P", "LINC02044"):
        fa = REF / f"promoter_{gene}.fa"
        if not fa.exists() or gene not in coords:
            continue
        info = coords[gene]
        iv = interval_from_record(gene, info["seq_region_name"], info["start"],
                                  info["end"], info["strand"], "ensembl_gene")
        if read_cached(iv) is None:
            seq = "".join(fa.read_text().strip().split("\n")[1:]).upper()
            write_cache(iv, seq)
            seeded.append(gene)
    return seeded


# --------------------------------------------------------------------------- #
# Ensembl fetch (the only networked step)
# --------------------------------------------------------------------------- #
def fetch_interval(iv: Interval, session=None, attempts: int = 6,
                   timeout: int = 90) -> tuple[str | None, str]:
    """Fetch one interval, caching on success. Returns (sequence, status).

    Retries with exponential backoff because this endpoint is unreliable here.
    A terminal failure returns (None, reason) and is recorded by the caller -
    never silently dropped, and never substituted from another source.
    """
    cached = read_cached(iv)
    if cached is not None:
        return cached, "cached"

    import requests
    sess = session or requests.Session()
    url = f"{ENSEMBL_SEQ}/{iv.region}?content-type=text/x-fasta"
    last = ""
    for attempt in range(attempts):
        try:
            r = sess.get(url, timeout=timeout)
            if r.status_code == 200:
                seq = "".join(r.text.strip().split("\n")[1:]).upper()
                if seq:
                    write_cache(iv, seq)
                    return seq, "fetched"
                last = "empty body"
            else:
                last = f"HTTP {r.status_code}"
        except Exception as exc:                                  # noqa: BLE001
            last = f"{type(exc).__name__}"
        time.sleep(min(2 ** attempt, 30))
    return None, f"failed after {attempts} attempts ({last})"


# --------------------------------------------------------------------------- #
# GENCODE v44 TSS
# --------------------------------------------------------------------------- #
_ATTR = re.compile(r'(\S+) "([^"]*)"')


def gencode_tss_records(symbols: set[str], gtf: Path | str = GTF) -> dict[str, dict]:
    """Gene-level bounds plus canonical/MANE transcript TSS from GENCODE v44.

    Streamed, because the GTF is ~49 MB compressed and this machine shares 16 GB
    with everything else (DEVELOPMENT.md).

    Returns per symbol: chrom, strand, gene start/end, and the TSS of the
    MANE_Select transcript where tagged, else Ensembl_canonical, else the
    longest transcript - the selection rule being fixed here, in advance, rather
    than chosen after seeing motif results.
    """
    want = set(symbols)
    out: dict[str, dict] = {}
    tx: dict[str, list[dict]] = {}

    with gzip.open(gtf, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("gene", "transcript"):
                continue
            attrs = dict(_ATTR.findall(f[8]))
            sym = attrs.get("gene_name")
            if sym not in want:
                continue
            chrom = f[0][3:] if f[0].startswith("chr") else f[0]
            strand = 1 if f[6] == "+" else -1
            if f[2] == "gene":
                out.setdefault(sym, {}).update({
                    "chrom": chrom, "strand": strand,
                    "gene_start": int(f[3]), "gene_end": int(f[4]),
                    "gene_id": attrs.get("gene_id", ""),
                    "gene_biotype": attrs.get("gene_type", ""),
                })
            else:
                # A GTF line can carry several `tag` attributes and the regex
                # dict keeps only the last, so the tags are detected on the raw
                # attribute text instead.
                tx.setdefault(sym, []).append({
                    "transcript_id": attrs.get("transcript_id", ""),
                    "start": int(f[3]), "end": int(f[4]), "strand": strand,
                    "chrom": chrom,
                    "length": int(f[4]) - int(f[3]) + 1,
                    "mane": 'tag "MANE_Select"' in f[8],
                    "canonical": 'tag "Ensembl_canonical"' in f[8],
                })

    for sym, recs in tx.items():
        if sym not in out:
            continue
        mane = [r for r in recs if r.get("mane")]
        canon = [r for r in recs if r.get("canonical")]
        chosen = (mane or canon or sorted(recs, key=lambda r: -r["length"]))[0]
        rule = ("MANE_Select" if mane else
                "Ensembl_canonical" if canon else "longest_transcript")
        tss = chosen["start"] if chosen["strand"] == 1 else chosen["end"]
        out[sym].update({"transcript_id": chosen["transcript_id"],
                         "transcript_tss": tss,
                         "transcript_selection_rule": rule,
                         "n_transcripts": len(recs)})
    return out


#: Records already parsed in this process, so a run that needs several gene
#: sets does not re-stream the 49 MB GTF once per set (11 passes -> 1).
_RECORD_CACHE: dict[str, dict] = {}


def cached_tss_records(symbols: set[str], gtf: Path | str = GTF) -> dict[str, dict]:
    """`gencode_tss_records` with process-level memoisation per symbol."""
    missing = {s for s in symbols if s not in _RECORD_CACHE}
    if missing:
        _RECORD_CACHE.update({s: {} for s in missing})      # remember the misses too
        _RECORD_CACHE.update(gencode_tss_records(missing, gtf))
    return {s: _RECORD_CACHE[s] for s in symbols if _RECORD_CACHE.get(s)}


def gencode_intervals(symbols: set[str], level: str = "gene",
                      upstream: int = UPSTREAM, downstream: int = DOWNSTREAM,
                      gtf: Path | str = GTF,
                      ) -> tuple[dict[str, Interval], list[str]]:
    """Promoter intervals for `symbols` from GENCODE v44.

    `level='gene'` mirrors the original's gene-level TSS rule; `level='transcript'`
    uses the selected canonical transcript. Unmapped symbols are returned
    separately and are never dropped silently.
    """
    recs = cached_tss_records(symbols, gtf)
    intervals: dict[str, Interval] = {}
    unmapped = []
    for sym in sorted(symbols):
        r = recs.get(sym)
        if not r or "gene_start" not in r:
            unmapped.append(sym)
            continue
        if level == "transcript" and "transcript_tss" in r:
            # The window is built from the transcript TSS itself: passing it as
            # both start and end makes promoter_window pick it on either strand.
            tss = r["transcript_tss"]
            _t, rs, re_ = promoter_window(tss, tss, r["strand"], upstream, downstream)
            iv = Interval(gene=sym, chrom=r["chrom"], start=rs, end=re_,
                          strand=r["strand"], tss=tss,
                          tss_source=f"gencode_transcript:{r['transcript_id']}",
                          upstream=upstream, downstream=downstream)
        else:
            iv = interval_from_record(sym, r["chrom"], r["gene_start"],
                                      r["gene_end"], r["strand"],
                                      "gencode_gene", upstream, downstream)
        intervals[sym] = iv
    return intervals, unmapped
