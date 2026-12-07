# Final editorial assessment

The narrative validation the brief asks for (Part 10.2), answered question by
question with evidence, followed by the rendered-document inspection (Part 10.3)
and an assessment against the completion standard (Part 13).

---

## 1. Narrative validation, questions 1–10

A "yes" to any of questions 2–7 requires investigation and usually removal. All
six are **no**.

### Q1. Does the paper describe one completed research study? — **Yes**

The Methods preamble now opens by stating the study type and says "the
procedures below describe the analysis as conducted." Methods states four
differential-expression methods, not one method plus additions. The Results
report what the analysis found. The Discussion interprets those results. The
Conclusions state what the data do and do not establish. There is no second
narrative running alongside.

### Q2. Does any section discuss original versus revised analyses? — **No**

`scan_historical_language.py` scans all four manuscripts against 21 pattern
families, reading whole documents so a phrase split across wrapped lines is
still found: **0 findings**. Specifically absent from all four:

| Phrase | Occurrences |
|---|---:|
| "the original analysis" | 0 |
| "the revised analysis" / "the revised synthesis" / "the revised published criterion" | 0 |
| "the revision" / "this revision" / "revision stage" | 0 |
| "first-pass" / "initial submission" / "earlier submission" | 0 |
| "previous version" / "earlier draft" | 0 |
| "reproduced exactly" | 0 |

Four passages that could have been read either way were made explicit rather
than deleted, because the thing they referred to was genuinely prior *published*
work: "§3.2 The **published** null is confirmed"; "the promoter-motif
interpretation reported in the **prior meta-analysis**"; "re-running **that
study's own** assembly pipeline on **its own** reads" (Wang et al.'s); and
"approval and consent were obtained by the original studies", kept unchanged
because it means the source GEO cohorts and is standard ethics wording.

### Q3. Does the manuscript narrate internal revision stages? — **No**

No occurrence of "stage *n*" in any of the four manuscripts. The project's
fifteen internal development stages appear nowhere. `results/revised/...` paths
do appear, as the *source attributions* under figures and tables — those are
file locations the numerical gate reads at run time, not narrative.

### Q4. Does it discuss Git commits or version-control chronology? — **No**

The "each revision stage's design was committed to version control before that
stage's results existed" sentence was removed with `N-01`. Three remaining
matches for version-control vocabulary were read and are data-availability
facts, not chronology:

| Location | Text | Assessment |
|---|---|---|
| §2.9 | "promoter sequences are committed alongside the code, so the motif step runs offline" | where an input lives |
| Availability statement | "held in a version-controlled repository" | where the outputs live |
| Availability statement | "promoter sequences committed so the motif step runs offline" | as above |

No commit hash, branch name, tag, ordering claim or dated chronology appears in
any manuscript.

### Q5. Does it defend the revision process? — **No**

The three defensive constructions are gone: the preregistration paragraph
(`N-01`), the §2.9 claim-audit paragraph (`N-05`), and the §3.11
original-versus-revised reconciliation (`N-14`). Nothing in any manuscript
argues for the legitimacy of how the work was produced. The qualifications that
remain are qualifications **of the findings** — λ is not FDR control, moderate
stability is not replication, the motif analysis establishes no mechanism — not
defences of a process.

### Q6. Does it confuse internal audit evidence with scientific methodology? — **No**

This was the subtlest defect and it needed structural work, not word changes.

| Internal apparatus | Was | Is now |
|---|---|---|
| the claim-audit table (`stage14/claim_to_evidence_audit.tsv`) | named in Methods §2.9 as part of the method | not in any manuscript; its substance, that every number derives from a committed output, sits in the availability statement |
| the validation gate | described in Methods §2.9 | not in any manuscript |
| version-control ordering as checkable evidence | asserted in the Methods preamble | not in any manuscript |
| DOCX document properties | pointed at the internal claim-audit path, and travelled to the journal inside the file | describe the study; an internal pointer now **fails** two inverted checks |

The gate, the table and the assertions all still exist and still run. They are
simply no longer presented as science. One remaining match — a GTEx retrieval
manifest path cited in reference 32 — is retrieval provenance for an external
resource in a reference entry, which is where such a note belongs.

### Q7. Does it contain unnecessary explanations about preregistration? — **No**

The word and every variant appear **zero** times in all four manuscripts. This
is enforced, not merely done: `check_manuscript_consistency.py` carries an
absence check over the whole manuscript, and `test_stage15` carries a second.

The methodological fact the removed paragraph carried **survives**, stated as a
fact rather than a defence: "the leave-one-cohort-out stability criteria were
fixed before the leave-one-cohort-out analyses were run." `test_stage15` asserts
that sentence is present. Both failure modes were therefore avoided — no false
claim of prespecification, and no defensive narrative.

### Q8. Does the Methods section explain what was actually done? — **Yes**

Each subsection now states its procedure directly: four DE methods named; two
motif background models named, with the correction applied across all 769
HOCOMOCO v11 motifs; deconvolution with its refusals; the simulation with its
parameterisation; the stability criteria with their thresholds. The section is 84
words shorter and contains more method than it did, because the words removed
were about the study's history rather than its procedure. See
[`methods_reconstruction_report.md`](methods_reconstruction_report.md).

### Q9. Does the Discussion interpret scientific findings rather than development history? — **Yes**

All three Discussions open on the same finding in the same words — "**The
negative result is robust.** Under the published criterion no gene reaches FDR
significance…" — and proceed through where the apparent signal comes from, why
the replication criteria are not interchangeable, why calibration is not
false-discovery control, why annotation coverage is a first-order effect, what
the null licenses, and why the lncRNA evidence is weakest. Every subheading
names a scientific question. None names a stage, a version or a revision.

### Q10. Can an independent reader understand the study without knowing the project history? — **Yes**

A reader needs the published prior work (Tkachenko et al. 2025, Wang et al. 2026
— both cited) and nothing else. Specifically **not** needed: that the analysis
was run more than once; that an internal pre-submission review occurred; that
the project has development stages; that a validation gate exists; which code
was written when. Every cross-reference in the text points to a section, figure
or table of the paper itself.

### Summary

| Q | Question | Answer | Required action |
|---:|---|---|---|
| 1 | describes one completed study | **yes** | none |
| 2 | discusses original vs revised | **no** | none |
| 3 | narrates internal revision stages | **no** | none |
| 4 | discusses Git / version-control chronology | **no** | none |
| 5 | defends the revision process | **no** | none |
| 6 | confuses internal audit with methodology | **no** | none |
| 7 | unnecessary preregistration explanation | **no** | none |
| 8 | Methods explains what was done | **yes** | none |
| 9 | Discussion interprets findings | **yes** | none |
| 10 | readable without project history | **yes** | none |

## 2. Rendered and visual validation (Part 10.3)

Inspected structurally — the DOCX object model and the PDF text layer. **No page
was examined as an image**, because this environment has no page rasteriser
(`pdftoppm`/poppler, `pandoc`, LibreOffice and `wkhtmltopdf` were all verified
absent, not assumed). Properties that genuinely require looking at a rendered
page remain **NOT VERIFIED** and need a human or a rasteriser.

| Property | Result |
|---|---|
| section flow and order | **pass** — each variant matches its journal's required order |
| headings | **pass** — every required heading present and at the right level |
| paragraph transitions | **one defect found and fixed**, see below |
| cross-references | **pass** — section numbers renumbered once per variant; `audit_cross_section_consistency.py` reports 0 discrepancies |
| citations | **pass** — all 32 references render at their own number and all are cited in the text |
| tables | **pass** — the one real Word table renders; it is wide, as previously recorded |
| figures | **pass** — 31 figures per variant, 7 main; all present, all real PNGs, all matching their recorded md5 |
| legends | **pass** — identical across all four documents; no legend uncited |
| Markdown artefacts / internal comments | **pass** — no stray backticks, asterisks, pipes or HTML comments in any rendered document |
| pagination as rendered | **NOT VERIFIED** — no rasteriser |
| figure/table placement on the page | **NOT VERIFIED** — no rasteriser |
| line breaking and spacing as rendered | **NOT VERIFIED** — no rasteriser |
| clipped or overflowing text | **NOT VERIFIED** — no rasteriser |
| widows and orphans | **NOT VERIFIED** — no rasteriser |

### The defect found, and fixed

The shared markdown-to-DOCX renderer emitted **one Word paragraph per source
line** for list items. Because the markdown is hard-wrapped at about 78
characters, every wrapped bullet and every wrapped numbered Limitation had its
tail rendered as a separate, un-indented, justified body paragraph sitting
outside the list. Limitation 13 read, across a paragraph break:

> 13. **Six of nine promoter sequences were not archived** by the run that first
>
> produced them and were re-fetched; the serving Ensembl release is unrecoverable.

This was **pre-existing**, not introduced here — the frozen stage-15 DOCX shows
the same pattern — and it was found by this task's own rendered inspection.
Folding continuation lines back into their item fixed it: the canonical DOCX went
from 192 paragraphs to **177**, and every remaining lowercase-initial paragraph
is a table cell, which is correct. One fix covers all four documents, because
`build_journal_manuscripts.py` imports the renderer from
`build_stage10_documents.py`.

The same pass corrected the DOCX **document properties**, which pointed at an
internal audit table and travel to the journal inside the file. They now describe
the study, and two inverted checks fail if an internal pointer returns.

### Rendered artefacts

| Artefact | State | Size / pages |
|---|---|---|
| canonical `.docx` + `.xlsx` | **regenerated** | 177 paragraphs, 60,384 bytes |
| NARGAB `.docx` + `.pdf` | **regenerated** | 61,133 bytes / 21 pp |
| Scientific Reports `.docx` + `.pdf` | **regenerated** | 58,670 bytes / 19 pp |
| PLOS ONE `.docx` + `.pdf` | **regenerated** | 61,019 bytes / 21 pp |

## 3. Assessment against the completion standard (Part 13)

| Required | Met | Evidence |
|---|---|---|
| all three manuscripts describe one completed study | **yes** | Q1, Q8–Q10 above |
| no manuscript narrates the history of analytical revisions | **yes** | `scan_historical_language.py`: 0 findings in 4 manuscripts |
| the Methodology describes the final actual methods directly | **yes** | `methods_reconstruction_report.md` |
| the Abstracts describe the same scientific study | **yes** | `test_journal_variants` §6–7; no variant stronger than canonical |
| the Results contain the final verified results | **yes** | 87 of 87 claims re-derived from committed outputs, in each variant |
| the Discussion interprets those results | **yes** | Q9 above |
| legitimate exploratory and post hoc distinctions remain accurate | **yes** | facts 14, 15, 17; the enrichment and motif findings are still labelled exploratory |
| no false claim of preregistration introduced | **yes** | 0 occurrences; absence enforced by two independent checks |
| no unnecessary defensive preregistration narrative remains | **yes** | Q7 above |
| the scientific numbers are unchanged | **yes** | claim-set diff: 0 claims changed their required text |
| the limitations are preserved | **yes** | 15 of 15 in all four documents, extracted at run time |
| journal-specific requirements remain satisfied | **yes** | every verified limit respected in all three |
| all three versions regenerated and checked | **yes** | all three markdown sources and all three rendered pairs current; gate 87/87 each |

**All thirteen conditions are met.**

## 4. The one item that was blocked, and is now cleared

NARGAB's `.docx` and `.pdf` could not initially be rewritten. Two `WINWORD`
processes started 2 December held
`results/revised/manuscript_reconstruction/nargab/manuscript_nargab.docx`
(`PermissionError` on write, with a live `~$nuscript_nargab.docx` lock file).
These were the author's own Word sessions, not this work's automation. Per the
standing instruction — do not delete a Word lock unless Word is verified closed,
no process is using the file, and the lock is genuinely stale; if uncertain,
leave it and report it — the lock was left untouched and reported.

Word was subsequently closed. The lock files are gone, the file is writable, and
it has been rebuilt and re-rendered. The evidence that the stale render really
was stale, and that the new one is not, is the PDF text layer itself:

| Phrase | NARGAB PDF before | NARGAB PDF now | SciRep | PLOS |
|---|---|---|---|---|
| "published null is confirmed" | absent | **present** | present | present |
| "previously proposed candidate" | absent | **present** | present | present |
| "run that first produced" | absent | **present** | present | present |
| "preregist…" | present | **absent** | absent | absent |
| "original analysis" | present | **absent** | absent | absent |
| "revised synthesis" | present | **absent** | absent | absent |

Page counts: NARGAB 22 → **21**, Scientific Reports **19**, PLOS ONE **21**.
Markdown artefacts are zero in all three PDFs and in all four DOCX files.

(The disambiguated Conclusions sentence extracts from the PDF as "the prior meta
-analysis" rather than "meta-analysis". That is Word's justification inserting a
space into the extracted text layer — a known extraction artefact in this
environment, already recorded in the earlier submission-readiness audit, not a
defect in the document.)

`--skip-docx-for <slug>` was added to `build_journal_manuscripts.py` during the
block so the other two journals could be rebuilt around it. It is kept for the
next time a file is held open; it is not needed now.

## 5. Open author decisions — unchanged, and still open

Nothing was decided on the authors' behalf. All three variants still carry these
as explicit, flagged queries:

| Decision | State |
|---|---|
| Public release of the analysis code and outputs | **open** — the manuscripts state plainly that they are not yet in the public repository |
| AD-02 authorship | **open** — the query is present in all three variants |
| AI-use disclosure wording | **open** — journal-neutral placeholder, explicitly marked not final |
| Funding and competing-interests statements | **open** — now reads "to be supplied by the authors" rather than implying a carried-forward approval |
| Journal selection | **open** — no journal selected, so no journal's required AI-use form of words can be applied |

## 6. Editorial judgement, stated plainly

The manuscripts now read as one completed study. The change was structural, not
cosmetic: a baseline-and-delta Methods section became a statement of what was
done; an internal verification apparatus stopped being presented as methodology;
a defensive paragraph about preregistration was replaced by the one narrow
factual statement that is actually true; and a side-by-side of earlier and
current p-values became a report of current ones.

Nothing about the science moved. The null is still null, the power is still low,
moderate stability is still not replication, the lncRNA question is still closer
to unanswered than to answered negatively, TXNIP still failed, and all fifteen
limitations are still there in all four documents. The two numerical claims that
were lost existed only to enforce the comparison that has been removed, and their
absence is now itself enforced.

The work is complete. All four manuscript sources and all four rendered
documents are current, validated, and free of the development narrative.
