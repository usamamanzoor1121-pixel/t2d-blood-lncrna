# Decision log entry: the "1kachenko" string — PENDING, not a blocker

Date opened: 2026-11-11. Status: **pending, deliberately not investigated further.**

## What it is

Review item 10 lists, among editorial defects, a typo "1kachenko" (evidently for
"Tkachenko", the first author of the 2025 cross-study meta-analysis this paper
extends).

## What was established, once

A full OOXML-package search — body paragraphs, tables, headers, footers,
footnotes/endnotes and text-box content — found **zero occurrences** in
`Manuscript-FINAL (2).docx`, and zero in the three other copies on this machine
(`Manuscript-FINAL.docx`, `Manuscript-FINAL (1).docx`,
`(02)Manuscript_FINAL 02-10-26.docx`). "Tkachenko" is spelled correctly in all 13
of its occurrences. Details in `docs/editorial_issues.md`.

## Decision

Treat this as an **unresolved editorial discrepancy** — most plausibly a typo in
a copy not available here, or a rendering/font-substitution artefact in a PDF
export (a glyph substitution turning "T" into "1" would explain it). Per
instruction:

- **No scientific analysis or manuscript content is altered on the basis of this
  string.** It has no bearing on any computation.
- **No further investigation time is spent on it.** The single OOXML search above
  is the complete extent of the effort.
- It is **not a blocker** for the computational revision.
- It stays open only in case it becomes relevant to final correspondence with
  Dr. Medvedeva, where the honest response is simply: "not present in the copy we
  hold; please tell us which file you read."

The two editorial defects that **are** real and confirmed — "publically" (one
occurrence) and the reference-numbering collision where two hand-typed
accession-only citations duplicate EndNote's numbers 4 and 5 — are tracked in
`docs/editorial_issues.md` and will be fixed in the manuscript rewrite, along
with the more serious factual error found during that verification (the Abstract
claims "all three" Wang et al. panel transcripts mapped to known genes, which
contradicts the manuscript's own Results §3.5 and Conclusions, where only two
are mappable).
