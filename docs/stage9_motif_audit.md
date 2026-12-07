# Stage 9 pre-implementation audit — motif analysis

Branch `scientific-revision-medvedeva`. Written **before** any Stage 9 analysis
code, per [`docs/revision_protocol.md`](revision_protocol.md) §A3. Resolves the
carried-forward deviation **B29** (Stage 8's motif re-run).

Stage 8 commits confirmed present: `0af04fb` (design), `0b75f8b` (engine),
`7862015` (figures/tests), `6bf0298` (docs). B29 is recorded at
`docs/revision_protocol.md` §B29 and in Part D. Working tree clean apart from
the pre-existing untracked `PROJECT_CLEANUP/`.

---

## 1. Original workflow reconstruction

Reconstructed from `04_motif_analysis.py`, `04b_motif_scan_remaining.py`,
`logs_motif.txt`, `logs_motif_remaining.txt`,
`data/reference/motif_gene_coords.json`, `data/tables/promoter_motif_hits.csv`
and the manuscript's §2.6 / §3.4 / Table 3.

| Step | What the original actually did |
|---|---|
| Input set | **9 genes**, hard-coded as the keys of `data/reference/motif_gene_coords.json` |
| Coordinate source | **Ensembl REST gene lookup** (cached in `motif_gene_coords.json`), assembly field `GRCh38`. **Not** the local GENCODE v44 GTF |
| TSS definition | **Gene-level** `start` if `strand == 1`, else gene-level `end`. Not the canonical transcript's TSS |
| Promoter window | **−2000 / +200 bp**, strand-aware (upstream/downstream swapped for the minus strand) |
| Sequence extraction | Ensembl REST `/sequence/region/homo_sapiens/{chr}:{start}-{end}:{strand}`, with `strand` passed to the API, so minus-strand genes are returned already reverse-complemented. Realised length **2,201 bp** for all 9 |
| Motif database | `data/reference/HOCOMOCOv11_meme.txt`, **769 motifs** parsed |
| Scanning | Hand-written PWM scan in `04_motif_analysis.py::scan_sequence`. Log-odds against a **uniform 0.25** background, pseudocount 0.01, **both strands**, keeping only the **single best-scoring position per (sequence, motif)** |
| Threshold | `score / max_achievable_score >= 0.85` — a fraction of the motif's own theoretical maximum, **not** a p-value or a log-odds cutoff |
| Aggregation | Hits sorted by score descending, **top 10 per gene retained** |
| Background sequences | **None** |
| Statistical test | **None** |
| Multiple-testing correction | **None** |
| Output | `data/tables/promoter_motif_hits.csv`, **90 rows** (9 genes × 10) |

### 1.1 The three genes that failed and were re-fetched separately

`logs_motif.txt` records `FAILED to fetch promoter sequence` for GABPB1-AS1,
SIGLEC17P and LINC02044 — Ensembl REST did not respond within the script's five
attempts. Those three were fetched out-of-band with `curl` into
`data/reference/promoter_<gene>.fa` and scanned by `04b_motif_scan_remaining.py`,
which re-executes the same scanning code and appends to the same CSV. The two
scripts are therefore one logical analysis run across two invocations.

### 1.2 What the manuscript claims from it

- Abstract / §3.4: "NR1H4 (FXR) motifs independently at two of these loci
  (TPCN1, SIGLEC17P), alongside PPARA and VDR at TPCN1"; "ZBED3 carried a HIF1A
  motif".
- Discussion (c): "for TPCN1 and SIGLEC17P, a coherent, non-arbitrary motif
  signature (PPARA, NR1H4/FXR, VDR …) **that was not selected post hoc from a
  larger candidate set**."
- Limitation (4): "Promoter motif matches are computational predictions, not
  validated regulatory interactions."

**All five named motifs are genuinely present in the committed results table**
(NR1H4 at TPCN1 and SIGLEC17P; PPARA and VDR at TPCN1; HIF1A at ZBED3). The
claims trace to real rows in a real file. The problem is not fabrication — it
is what those rows can support, which §4 addresses.

---

## 2. Exact input and output files

| Role | Path | Tracked? |
|---|---|---|
| Input coordinates | `data/reference/motif_gene_coords.json` | **yes** |
| Motif database | `data/reference/HOCOMOCOv11_meme.txt` | **yes** |
| Promoter FASTA (3 of 9) | `data/reference/promoter_{GABPB1-AS1,SIGLEC17P,LINC02044}.fa` | **no** — `.gitignore:10` |
| Promoter FASTA (other 6) | — | **never saved** |
| Result table | `data/tables/promoter_motif_hits.csv` | **yes** |
| Run logs | `logs_motif.txt`, `logs_motif_remaining.txt` | **no** — `.gitignore` (`logs_*.txt`) |
| Scripts | `04_motif_analysis.py`, `04b_motif_scan_remaining.py` | **yes** |

Checksums recorded at audit time:

| File | sha256 |
|---|---|
| `HOCOMOCOv11_meme.txt` | `fc0120a98da88f81281bc143a03731f46a3ee39a239cdc51b002f75fe4994a66` |
| `motif_gene_coords.json` | `4a6dd6cb74d1584e4d396565754f77fa0533f9f09f13fa0adf4278880dd1eebd` |

---

## 3. Recovered vs unrecoverable parameters

### Recovered in full
Input gene set; coordinates; TSS rule; window size and strand handling; sequence
source and exact URL form; motif database and its checksum; the scanning
algorithm, background model, pseudocount and both-strand behaviour; the 0.85
threshold; the top-10-per-gene truncation; the complete absence of any
statistical test.

### Unrecoverable, and labelled as such
1. **The Ensembl release serving the sequence on 2026-09-24.** The REST URL
   carries no release. GRCh38 primary sequence is stable across releases, and a
   direct check (below) reproduced one promoter byte-identically, so the risk is
   low — but the version itself cannot be recovered and is **not** asserted.
2. **Six of nine promoter sequences were never written to disk.** They can be
   re-fetched from the same endpoint using the committed coordinates, which is
   reproduction of the *procedure*; it is not re-use of the original bytes.
3. **Wall-clock tie-break order.** Not a parameter as such, but see §4.2: the
   top-10 selection is resolved by Python's stable sort over tied scores, hence
   by MEME-file order. Nothing in the original records this as a decision.

### Verified directly during this audit
Re-fetching the GABPB1-AS1 promoter from Ensembl REST with the committed
coordinates (`15:50352758-50354958:1`) returned **2,201 bp byte-identical** to
the saved `promoter_GABPB1-AS1.fa`. Sequence extraction is therefore exactly
reproducible. The endpoint is **reachable but unreliable** — a second request in
the same session timed out after 60 s, which is the same failure mode that cost
the original run three of nine genes. Stage 9 code must retry with backoff and
cache every sequence to disk.

---

## 4. The finding that determines what Stage 9 must do

### 4.1 No enrichment was ever computed

There is no background set, no null model, no p-value and no multiple-testing
correction anywhere in the original motif workflow. The manuscript's §2.6 and
Table 3 describe the procedure accurately as a scan with a score threshold, and
Limitation (4) correctly calls the matches computational predictions. But the
**word "enrichment" cannot be applied to this result at all**, and the
Discussion's inference that the pattern is "coherent, non-arbitrary" has no
statistical support in the analysis as run.

### 4.2 The reported scores are saturated, and the top-10 list is arbitrary

From the run logs and the committed table:

| | value |
|---|---|
| Motifs in the database | **769** |
| Motifs clearing 0.85 **per gene** | 58–80 (TPCN1 74, EPHA2 78, ZBED3 58, LINC01160 70, TM9SF4 67, LAS1L 73, GABPB1-AS1 76, SIGLEC17P 80, LINC02044 64) |
| Rows retained per gene | **10** |
| Retained rows with `score_frac_of_max == 1.0` | **86 of 90** |

A score of 1.0 means the best position in the 2,201 bp window matched the
motif's consensus **exactly**. For a short PWM scanned on both strands of 2.2 kb,
that is close to an expected outcome rather than a notable one — which is why
7.5–10.4% of the entire database clears the threshold in *every* promoter,
including the lncRNA and pseudogene promoters.

Because 86 of 90 retained scores are tied at exactly 1.0, `sort(key=-score)` on
a stable sort returns them in **dictionary insertion order**, i.e. the order the
motifs appear in the MEME file. **Which 10 of a gene's 58–80 qualifying motifs
reached Table 3 was therefore decided by HOCOMOCO file ordering, not by
evidence.** NR1H4, PPARA, VDR and HIF1A are real matches; so are roughly 60–70
other motifs per gene that were discarded by the truncation. This is the
single most important thing Stage 9 has to establish and report.

**Consequence for the Discussion claim.** "Not selected post hoc from a larger
candidate set" is true of the *genes* but false of the *motifs*: the motifs were
selected — 10 from 58–80 — by an undocumented ordering rule.

> ### ⚠ CORRECTION — the tie-break hypothesis above was tested and is FALSE
>
> This paragraph was written before Track A ran, and Track A refutes it. The
> retained top-10 equals the first 10 qualifying motifs in MEME-file order for
> **0 of 9 genes**. The error was mine: only **8–18** motifs per gene reach
> score 1.0, not ~60, so the top-10 is a *genuine score ranking* and the
> saturated motifs do not fill it by ordering alone.
>
> The audit text is left as written, because the protocol requires
> pre-implementation documents not to be edited once results exist. The
> corrected finding is recorded as deviation **B30** and reported in
> `docs/stage9_motif_report.md`:
>
> - the top-10 rule **is** a real score ranking, not a file-order artefact;
> - but truncation still discards tied-equal evidence — **19 perfect (1.0)
>   matches** were dropped across the nine genes, including **8 of SIGLEC17P's
>   18**, so reporting NR1H4 at SIGLEC17P while not reporting its equally
>   perfect RARG, SOX9, TGIF1 and UBIP1 matches is a selection among equals;
> - all five motifs the manuscript names were retained on score, not rescued by
>   ordering.
>
> The central criticism — that **no statistical test exists anywhere in the
> original workflow** — is unaffected and is what Phase D addresses.

### 4.3 Three further provenance discrepancies

1. **The motif input set is not the manuscript's candidate set.** The 9 scanned
   genes include **LINC01160**, which is absent from the Stage 6
   `ORIGINAL_CANDIDATES` list, and omit **H2AFY** and **ENSG00000261799**, which
   are in it. The manuscript calls them "the nine most promising candidates";
   Table 2's candidate list and this set are not the same objects.
2. **SIGLEC17P's coordinates are the pseudogene record.** `motif_gene_coords.json`
   gives `19:51,167,338–51,167,883`, biotype `transcribed_unprocessed_pseudogene`
   — the 546 bp record, not the 6,196 bp lncRNA record at the same locus. Stage 3
   §A.3 documented exactly this nested biotype conflict. The scanned "SIGLEC17P
   promoter" is the pseudogene TSS, and the two records' TSSs differ.
3. **"GENCODE-annotated TSS" is not what was used.** Manuscript §2.6 says the
   window was taken around "the GENCODE-annotated transcription start site";
   the coordinates are Ensembl REST **gene-level** bounds. For multi-transcript
   genes the gene bound and the canonical transcript TSS need not coincide.

---

## 5. Resource availability and genome-build compatibility

| Resource | Status |
|---|---|
| HOCOMOCO v11 MEME | **Committed**, checksum above. No re-download needed |
| Input coordinates | **Committed** |
| GRCh38 sequence | **No local genome FASTA exists** anywhere in the repository. Sequence must come from Ensembl REST (reachable, flaky) or be re-derived |
| GENCODE v44 GTF | Committed (`data/reference/gencode.v44.annotation.gtf.gz`), usable for transcript-level TSS sensitivity analysis |
| Stage 7 classification | `results/revised/stage7/stability_classification.csv.gz` |
| Stage 8 gene sets | `scripts/enrichment/gene_sets.py`, reusable unchanged |

**Build compatibility.** `motif_gene_coords.json` declares `assembly_name:
GRCh38`; GENCODE v44 is GRCh38; Ensembl REST serves GRCh38. All three agree, so
no liftover is required. This is asserted from the recorded assembly fields, not
assumed.

**Policy note.** No genome FASTA will be committed: at ~3 GB it is far outside
this repository's established practice, and `.gitignore` already excludes large
re-downloadable reference files with a documented fetch route. Promoter
sequences actually used will be cached under `results/revised/stage9/` and the
cache gitignored with its regeneration command recorded, mirroring the Stage 8
treatment of the external-evidence cache.

---

## 6. Known limitations, fixed before analysis

1. The original result cannot be re-derived from committed files alone: six of
   nine promoter sequences require a network fetch. Reproduction is of the
   procedure plus a verified-identical sequence check, not of archived bytes.
2. Ensembl REST is unreliable from this machine; a background set of hundreds of
   real promoters may not be obtainable at a reliable rate. The realised count
   will be reported, never padded.
3. WSL has no working DNS on this machine (deviation B28); network steps run
   from the Windows interpreter, computation runs offline in the WSL venv.
4. With 9 observed sequences, any per-motif enrichment test has very low power.
   A null result will be reported as low-powered, not as evidence of absence.
5. Motif occurrence is not binding, and nothing in this stage can establish
   transcription-factor activity in blood.

---

## 7. Proposed analysis plan

### Track A — exact reproduction
Re-run the original procedure unchanged: committed coordinates, the same window
and TSS rule, the same Ensembl endpoint, the same 769 motifs, the same scanning
function, the same 0.85 threshold and top-10 truncation. Compare row-for-row
against `data/tables/promoter_motif_hits.csv`. Report as **exact reproduction**
only if the rows match; otherwise **partial**, with the differing rows listed.
The tie-break hypothesis of §4.2 is tested explicitly by checking whether the
retained motifs are the first 10 qualifying motifs in MEME-file order.

### Track B — stability-informed protein-coding input
Pre-specified subsets, defined now, before any motif result is seen:
- **B1**: the 60 distinct protein-coding genes behind Stage 7's 82 rows;
- **B2**: the 3 genes moderately stable under all four DE methods
  (MCTS1, DIAPH1, GIMAP7);
- **B3**: the 28 distinct protein-coding `cohort-dependent` genes;
- **B4**: the 9 granule-cluster genes from Stage 8, and the same set minus CAMP
  and MMP8 (Phase F).

TSS and promoter windows for these come from **GENCODE v44** (committed), not
Ensembl, because the set is large and the local GTF is authoritative and
offline. The window definition is kept identical to the original (−2000/+200).

### Track C — lncRNA descriptive only
The Stage 8 lncRNA candidates. Reported descriptively. **No formal enrichment
test**, for the reasons Stage 8 already established and because, as §4.2 shows,
the per-sequence motif-saturation problem is worst exactly where the sequence is
all that is known. Kept strictly separate from Track B.

### Track D — backgrounds
1. **Dinucleotide-preserving shuffles** of each tested promoter (primary; exactly
   length- and composition-matched by construction, offline, and the standard
   control for this class of analysis). Mononucleotide shuffles are run too, so
   the contribution of dinucleotide structure is visible.
2. **Real matched promoters** sampled from GENCODE v44 protein-coding genes,
   matched on promoter GC content and length, fetched with retries and cached.
   The realised number is reported.

A whole-genome or uniform-random background is **not** used as primary: it would
make promoter sequence trivially distinguishable and is the error the Stage 8
background work already documented in a different guise.

### Phase D statistics, pre-specified
- Per (motif, gene-set) empirical p = P(observed hit count ≥ actual | background),
  from the shuffle ensemble.
- Testing family = the motifs actually tested in that set; BH within family;
  family sizes recorded. The project's own `meta_core.benjamini_hochberg`.
- Threshold sensitivity across 0.80 / 0.85 / 0.90 / 0.95.
- Window sensitivity across −2000/+200, −1000/+100, −500/+500.
- Transcript-selection sensitivity: gene-level bound vs MANE/canonical
  transcript TSS.
- Motif redundancy: cluster HOCOMOCO matrices by PWM similarity and by
  TF-family annotation; report clusters, not matrices, as findings.
- Leave-one-gene-out for every set small enough to need it.

### Phase F — relationship to Stage 8
Explicitly tested, with the binding constraint carried through: the Stage 8
granule enrichment is **not** an independent replication, and no motif overlap
with the same genes may be described as confirming it.

---

## 8. Consequential scientific decisions

None require human input. Every decision above is resolvable from the
repository's own records and its established conventions:

- Track A uses the 9 genes **as actually scanned**, including LINC01160 and the
  pseudogene-record SIGLEC17P, because Track A's question is "what did the
  submitted analysis produce?" The discrepancies in §4.3 are reported, not
  repaired, inside Track A.
- Track B uses GENCODE v44 rather than Ensembl REST because the local resource
  is committed, offline and authoritative, and because Track B is explicitly a
  *reconstruction*, not a reproduction.
- The 0.85 threshold is retained as the primary for comparability with the
  original and varied as a sensitivity analysis, rather than replaced.

Two things are flagged for the manuscript rather than for a decision here: the
input-set discrepancy (§4.3.1) and the Discussion's "not selected post hoc"
sentence (§4.2), both of which will need wording changes regardless of what the
re-analysis finds.

---

## 9. Reproduction-status vocabulary, fixed in advance

| Label | Meaning |
|---|---|
| **Exact reproduction** | Same inputs, same parameters, same code path; output matches the committed table row-for-row |
| **Best-effort reconstruction** | A parameter or resource had to be re-derived rather than re-used; stated per item |
| **Improved sensitivity analysis** | A deliberate methodological change (background, statistics, redundancy); never described as reproduction |

Category 2 and 3 results are never reported under category 1's label.
