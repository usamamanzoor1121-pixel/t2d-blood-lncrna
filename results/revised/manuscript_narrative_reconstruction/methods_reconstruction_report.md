# Methods reconstruction — report

The Methods section was where the brief's example sat, and it was the section
most distorted by development narrative: not because it had the most instances
(the Discussion and the Statements each had more), but because the distortion
was structural. The section described *how the study had changed* in place of
*what the study did*.

This report gives each Methods subsection's before and after, and states what
survived.

---

## 1. The defect, stated precisely

A Methods section answers one question: what was done, in enough detail to be
repeated. The section as it stood answered a different one: what is different
now from before. Three mechanisms:

| Mechanism | Effect on the reader |
|---|---|
| **Baseline-and-delta framing** — "The original analysis used X. The revision adds Y." | The reader must reconstruct the actual method by addition. The method is never stated. |
| **Process evidence presented as method** — version-control ordering, the claim-audit table, the validation gate | The reader is shown the authors' quality apparatus and must decide whether it is part of the science. It is not. |
| **Pre-emptive defence** — a paragraph explaining why the work is not a preregistration | The reader is addressed as a sceptical referee rather than as a scientist reading a paper. |

None of these is a small infelicity of wording. Each changes who the Methods
section is written for.

## 2. Subsection by subsection

### §2 preamble — `N-01`, REMOVE+REWRITE

**Before**

> The original analysis and the revision are distinguished throughout. Each
> revision stage's design was committed to version control before that stage's
> results existed, so the ordering is independently checkable. **This is
> nonetheless not a preregistration**, and nothing here should be described as
> preregistered: the data had already been analysed once, so no design written
> afterwards could be blind to them…

**After**

> This is a secondary analysis of primary expression data from public cohorts;
> no new samples were generated and no experimental validation was performed.
> The procedures below describe the analysis as conducted. Analyses that are
> exploratory rather than confirmatory are identified as such where they are
> reported, and the leave-one-cohort-out stability criteria were fixed before
> the leave-one-cohort-out analyses were run.

**Removed:** the original-versus-revised frame; the version-control chronology;
the preregistration defence.

**Retained:** the study type, stated plainly, which is what a Methods preamble is
for; the exploratory/confirmatory distinction, which is required transparency;
and the one genuine advance-specification fact — the stability criteria predate
the analyses that use them.

That last point is the whole resolution of the preregistration problem. There
were two ways to get it wrong: claim prespecification the study does not have,
or explain at length why it does not. The correct statement is the narrow
factual one, with no mention of registration at all. The word and its variants
now appear **nowhere** in any of the four manuscripts, and
`check_manuscript_consistency.py` enforces that as an absence check over the
whole document.

### §2.2 Differential expression — `N-02`, REWRITE

**Before**

> The original analysis used Welch's t-test [10] alone. The revision adds DESeq2
> [9,18], edgeR [19] and limma-voom [20] — reference [9] being the
> negative-binomial count model from which DESeq2 derives.

**After**

> Four differential-expression methods were applied where the data permit:
> Welch's t-test [10], DESeq2 [9,18], edgeR [19] and limma-voom [20] —
> reference [9] being the negative-binomial count model from which DESeq2
> derives.

The clearest case of baseline-and-delta. The method is four methods. Saying so
directly is shorter, and it is the first time the section states what was
actually run. Nothing was lost: the per-cohort method coverage, including the
two cohorts that support only two methods and GSE184050's single-method
contribution, is reported where it belongs, in the Results, and is still
asserted by `test_stage11`.

### §2.8 Stability, enrichment and motif analysis — `N-03`, REWRITE

**Before**

> Promoter motif analysis was reproduced exactly by executing the original code,
> then re-analysed with the statistics it lacked: dinucleotide-preserving
> shuffles [29] of the same promoters and 200 real promoters… Coordinates in the
> original came from an Ensembl REST [13] gene-level query…

**After**

> Promoter motif analysis was performed against two background models:
> dinucleotide-preserving shuffles [29] of the same promoters, and 200 real
> promoters of whole-blood-expressed genes. Benjamini–Hochberg correction was
> applied across all 769 HOCOMOCO v11 motifs [14], with motif-similarity
> clustering and leave-one-gene-out assessment. Promoter coordinates were taken
> from an Ensembl REST [13] gene-level query…

"Reproduced exactly by executing the original code, then re-analysed with the
statistics it lacked" is a two-stage development account. The method is a motif
scan against two backgrounds with multiple-testing correction. The *finding* —
that a scan with no background model returns 90 motif–gene pairs while nothing
is enriched against real promoters — is a result, and it stays in §3.10, where
the heading now reads "Motif analysis: background-dependent and biologically
unsupported" rather than "reproduced exactly".

### §2.9 Reproducibility — `N-04` REWRITE, `N-05` REMOVE

`N-04`, before:

> The original motif step additionally depended on live Ensembl REST [13]
> queries whose sequences were not archived; the revision commits those
> sequences so the step now reproduces offline.

After:

> Promoter sequences are committed alongside the code, so the motif step runs
> offline without live Ensembl REST [13] queries.

Same fact, no chronology. The gap itself — six of nine sequences were not
archived by the run that first produced them, and the serving Ensembl release is
unrecoverable — is **retained as Limitation 13**, which is where a
reproducibility gap belongs.

`N-05` removed a paragraph outright:

> The numerical claims checked by our validation gate are linked to the
> version-controlled outputs they derive from in a claim-audit table
> (`results/revised/stage14/claim_to_evidence_audit.tsv`), which records for
> each claim the text required in the manuscript and the committed file it was
> re-derived from; all 89 such claims are traced…

This is the project's internal verification apparatus. It is genuinely useful and
it genuinely runs, but it is not a method of the study, and naming an internal
audit file inside the Methods invites a reviewer to treat the audit as evidence.
The substance a reader needs — that every reported number derives from a
committed output — moved into the data and code availability statement (`N-18`),
which is the statement whose job that is.

The gate, the table and the test assertions all still exist and still run. What
changed is that the manuscript no longer presents them as science.

## 3. Statements and declarations

Ten edits, the second-largest concentration after the Discussion. These were
written as a running account of a branch that had not been pushed.

| Edit | Before | After |
|---|---|---|
| `N-18` | "The analyses reported in **this revision** are not yet in that public repository… held in a local version-controlled **revision branch**" | "**The analysis code and outputs for the work reported here** are not yet in that public repository… held in a version-controlled repository" |
| `N-31`, `N-32`, `N-51` | "The **original analysis pipeline** is public at…" | "A public repository… holds the **Nextflow-orchestrated reference-preparation and cohort-assembly code**" |
| `N-33`, `N-41` | "enrichment and motif **re-analyses**" | "enrichment and motif **analyses**" |
| `N-34`, `N-35`, `N-36`, `N-42` | "**The revision code** … held on a local version-controlled branch that has not been pushed" | "The **analysis code and derived outputs for this study** are not yet in the public repository" |
| `N-37`, `N-38`, `N-41` | "not in the author list of **the submitted manuscript**" | "not in the author list **of record**" |
| `N-39`, `N-40` | "*(Unchanged from **the submitted manuscript**.)*" | "*(**To be supplied by the authors**.)*" |

Two points about these.

- **What is and is not public did not change.** The public repository still holds
  only the cohort-assembly and reference-preparation pipeline; the rest of the
  analysis code is still not public; no DOI exists; nothing was softened. The
  component that *is* public is now named by what it is, which is strictly more
  specific than "the original analysis". `test_stage14` was re-pointed to assert
  that concrete naming.
- **The open author decisions stayed open.** AD-02 authorship, the AI-use
  disclosure wording, and the code-release decision are still flagged in all
  three variants. `N-39`/`N-40` are the one place where the wording became
  *less* settled, deliberately: "unchanged from the submitted manuscript" implied
  a declaration had been carried forward and approved, when in fact the funding
  and competing-interests statements are still awaiting the authors. Saying "to
  be supplied by the authors" is the accurate state.

## 4. References preamble — `N-19`, REMOVE+REWRITE

Before:

> *Entries 1–14 are the submitted manuscript's own references, carried forward
> and renumbered consistently (the submitted version numbered two entries "4."
> and two "5."). Entries 15–29 were added by the revision; each was retrieved
> from Europe PMC…*

After:

> *Author lists, titles, journals, years and pagination were verified against
> Europe PMC records; entries identified by accession or portal version carry an
> access date.*

A reference list's provenance note should say how the entries were verified, not
which draft each entry entered in. The verification claim itself is retained and
is still checked by the reference audit.

## 5. What the Methods section now does, and does not, contain

| Contains | Does not contain |
|---|---|
| the study type and its scope | any comparison to an earlier run of this analysis |
| what was done, in the order it was done | version-control or commit chronology |
| four DE methods, named | the project's validation gate or claim-audit table |
| two motif background models, named | any mention of preregistration |
| the exploratory/confirmatory distinction | any defence of the analysis's own history |
| the one genuine advance-specification fact | internal stage numbering |

## 6. Verification specific to the Methods

| Check | Result |
|---|---|
| `check_manuscript_consistency.py`, no claim of prospective registration anywhere | pass |
| `test_stage15`, Methods states the stability criteria predate those analyses | pass |
| `test_stage15` §6, claim-audit checks re-pointed to the availability statement | pass |
| `test_journal_variants` §2, Methods byte-identical across all three variants and the canonical | pass, 4 of 4 |
| `scan_historical_language.py` over Methods | 0 findings |
| numerical gate, Methods-derived claims | included in 87 of 87 |

Methods body length: **1,039 words before, 955 after** — a net 84 words shorter,
all of it development commentary. No procedure, parameter, threshold or
reference was removed. The whole manuscript went from 8,938 to 8,727 words
(−211).
