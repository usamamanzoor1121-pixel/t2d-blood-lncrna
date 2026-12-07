# Visual and structural manuscript QA

133 checks across three DOCX and three PDF files: **99 PASS, 18 PARTIAL,
15 NOT VERIFIED, 1 FAIL.** Machine-readable in `visual_qa_checks.json`.

---

## 1. Scope — what "visual" means here, stated before the results

**No page was seen as an image. No visual proofing was performed.** This
environment has no page-rasterisation tool: `pdftoppm`/poppler, `pandoc`,
LibreOffice and `wkhtmltopdf` are all absent, which was verified rather than
assumed. Everything reported below is **structural inspection** of the PDF's
extracted text layer and the DOCX object model.

The five properties that genuinely require looking at a rendered page are
marked **NOT VERIFIED** for all three manuscripts, 15 checks in total:

- page breaks and pagination as rendered;
- figure and table placement on the page;
- paragraph spacing and line breaking;
- clipped or overflowing text;
- widows and orphans in the typographic sense.

A human must do these, or a rasteriser must be installed. This report does not
describe its programmatic checks as proofreading.

## 2. PDFs inspected

The three variants **had no PDF** before this audit — only the canonical
Stage 15 manuscript did. Three were rendered for inspection, via the locally
installed Word, into
`results/revised/submission_readiness/rendered_pdf/` — deliberately **outside
the baseline directories**, so the audited manuscript files remain
byte-identical to commit `2ffb466`.

| Variant | Pages | Bytes |
|---|---:|---:|
| NAR Genomics and Bioinformatics | 22 | 582,276 |
| Scientific Reports | 19 | 566,313 |
| PLOS ONE | 22 | 580,502 |

## 3. What passed, in all three

| Property | Result |
|---|---|
| PDF parses, not encrypted | PASS |
| metadata title matches the manuscript title | PASS |
| no blank or near-empty pages | PASS — every page carries text |
| no heading orphaned at a page foot | PASS — none detected in extracted text order |
| no replacement or undefined glyphs | PASS — zero U+FFFD |
| affiliation superscripts survive | PASS — ¹²³ recovered from the text layer |
| every in-text citation resolves | PASS — cited 1–32, all within range |
| bibliography complete and numbered 1..32 | PASS — exactly 32 entries, sequential |
| no reference listed but never cited | PASS — all 32 cited (see D-03) |
| figures cited in ascending order 1..7 | PASS |
| main tables cited in ascending order 1..7 | PASS |
| all seven figure legends present | PASS |
| table notes section present | PASS |
| each legend matches its mapped figure source file | PASS — all 7 legend topics agree with the committed source stems |
| no markdown syntax survived rendering | PASS — zero `**`, backticks or pipe rows |
| no leaked stage references, TODO/FIXME, "TO BE VERIFIED", placeholder brackets, baseline filename, internal status note, or journal-neutral-placeholder wording | PASS |

## 4. Journal-specific structure

| Requirement | Result |
|---|---|
| **Scientific Reports:** Methods placed after Discussion | PASS — section order is 1. Introduction, 2. Results, 3. Discussion, 4. Methods |
| **Scientific Reports:** Discussion carries no subheadings | PASS — zero Heading-3 elements under section 3 |
| **Scientific Reports:** all 15 limitations retained inside the Discussion | PASS — 15 of 15 distinct lead-ins found |
| **PLOS ONE:** rationale paragraph present | PASS |
| **PLOS ONE:** rationale does not claim a replication design that was not conducted | PASS — no such claim; the paragraph states a reanalysis of primary data and gives three reasons |
| **PLOS ONE:** Materials and Methods precedes Results | PASS |
| **NARGAB:** FAIR/open-source statement does not imply unpublished code is already public | **FAIL — see §5** |

## 5. The one FAIL

**NARGAB's code-availability statement asserts, in the present tense, that
unpublished code is already public.** It reads:

> "All analysis code for the present work **is released** under the same
> open-source licence in that repository…"

That is not true today: 113 of 124 code files are unpublished
(`code_release_readiness.md` CR-01). The statement is immediately followed by
a clearly marked author-action block saying the release has not happened and
that the manuscript must not be submitted before it has, so the document read
as a whole is not deceptive. But the two are separable — and the author-action
blocks are exactly what must be stripped before submission (§6). Strip them
and a false claim remains.

The Scientific Reports and PLOS ONE versions carry the same risk in weaker
form ("The code for the analyses reported here **is available** in the same
repository").

Minimal corrections for all three are specified in `proposed_corrections.md`.
They are **not applied**: Part 10 restricts this stage to recording defects.

## 6. The 18 PARTIAL results — internal blocks present by design

Each manuscript contains, by deliberate design:

- 1 × `AUTHOR ACTION REQUIRED BEFORE SUBMISSION` block (the code-release gate);
- 2 × `AUTHOR QUERY` blocks (AD-02 authorship, and the journal-specific item);
- 3–4 × `AD-xx` decision identifiers.

These are submission guards, not leaked drafting notes: they exist so the
manuscript cannot be uploaded while its availability statements are untrue.
They are nonetheless **internal process language that must not reach an
editor**, which makes them a genuine blocker counted as PARTIAL rather than
PASS.

**The real gap is that no submission-clean build path exists.**
`build_journal_manuscripts.py` has no mode that strips the guard blocks, so
producing an uploadable file today means hand-editing a generated DOCX —
precisely the practice this project has avoided since Stage 10. Recommended
addition specified in `proposed_corrections.md` (C-04): a
`--submission-clean` flag that removes the guard blocks and **refuses to run
unless the conditions they guard have been satisfied**.

## 7. What a human still has to do

1. Open each of the three PDFs and read every page — the 15 NOT VERIFIED
   checks in §1.
2. Confirm each of the 7 main figures is the intended image. This audit
   verified filename, md5, PNG validity and legend-to-source agreement; it did
   not look at any image.
3. Confirm the inline device-comparison table in §3.6 renders legibly; it is
   the only real Word table in each document and is wide.
