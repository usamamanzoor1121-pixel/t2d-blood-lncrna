# Porting the PLOS ONE .docx edits — decision list

21 hand edits were found in the author-edited `.docx`. They follow one
consistent pattern: removal of contrastive "rather than X" clauses.

**Six are safe to adopt. Fifteen delete content and are held for the author.**
Five of the fifteen remove qualifications that are on the protected list, so
they cannot be applied as an editorial matter at all.

## Why this was not applied automatically

An automated port was attempted and reverted. Replacing the minimal changed
*fragment* is unsound here, because fragments like `'group '`, `'— '` and
`'rather than'` are not unique in the manuscript: first-match replacement
turned "disease-complication subgroups" into "disease-complication subs",
unbalanced two em-dash pairs, and rewrote the exploratory/confirmatory clause
that this very list marks as protected. Both files were restored from
`0e91d4f` and verified byte-identical.

Applying these needs **paragraph-anchored** replacement, with the target
paragraph matched in full, and each change read in place. The table below is
the input to that.

| # | Verdict | Where | Change | Reason |
|---|---|---|---|---|
| 1 | **ADOPT** | plos_overlay | ` rather than pooling` → `, did not pool`; ` rather than` → `, not` | Meaning preserved. 'rather than pooling published results' becomes ', did not pool published results'. |
| 2 | **KEEP ORIGINAL** | plos_overlay | ` rather than assuming it` → ``; ` data rather than pooling published effect estimates` → `` | Deletes 'data rather than pooling published effect estimates'. That clause is the distinction between an individual-dataset reanalysis and a literature meta-analysis of reported results, and docs/study_design.md makes the same point. |
| 3 | **KEEP ORIGINAL** | canonical | `rather than confirmatory ` → `` | Deletes 'rather than confirmatory'. The exploratory/confirmatory distinction is required transparency and is explicitly protected. |
| 4 | **KEEP ORIGINAL** | canonical | ` rather than guessed` → `` | Deletes 'rather than guessed'. The clause asserts that deprecated identifiers were resolved authoritatively rather than inferred. |
| 5 | **KEEP ORIGINAL** | canonical | ` rather than forced` → `` | Deletes 'rather than forced'. Asserts the biotype assignment was not coerced. |
| 6 | **ADOPT** | canonical | `group ` → `` | Drops one redundant word. No content. |
| 7 | **ADOPT** | canonical | ` rather than` → `, not from` | Meaning preserved. |
| 8 | **KEEP ORIGINAL** | canonical | `, not assumed` → `` | Deletes 'not assumed'. Determinism of the randomised components was verified by re-running; the clause records that it was checked. |
| 9 | **KEEP ORIGINAL** | canonical | ` rather than s` → `. A gene's `; `en` → `idence base therefore differs by method, by model and by cohort, and the three are not interchangeable`; ` A gene's ev | Deletes an entire methodological sentence: a gene's evidence base differs by method, by model and by cohort, and the three are not interchangeable. |
| 10 | **KEEP ORIGINAL** | canonical | ` rather than measured cell counts` → `` | Deletes 'rather than measured cell counts'. xCell returns enrichment scores and NOT measured cell fractions; this is one of the seventeen protected facts. |
| 11 | **ADOPT** | canonical | ` rather than summarising` → `` | Rhetorical only. |
| 12 | **ADOPT** | canonical | `rather than` → `, not` | Meaning preserved. |
| 13 | **KEEP ORIGINAL** | canonical | `, and were recorded as such rather than forced into a fi` → `. Three qualifications tra`; `-fold split. Three qualifications travel with this result and should | Restructures away 'three qualifications travel with this result and should not be separated from it', which is what keeps the qualifications attached to the nested-CV finding. |
| 14 | **KEEP ORIGINAL** | canonical | `→` → ` that `; `, and we prefer to say so rather than quote one that assumes independence the design does not provide` → `` | Deletes the stated reason for not quoting a p-value that would assume an independence the design does not provide. |
| 15 | **ADOPT** | canonical | ` rather than whole blood —` → `, not whole blood,`; `— ` → `` | Meaning preserved, but the surrounding em-dashes must be rebalanced by hand. |
| 16 | **KEEP ORIGINAL** | canonical | ` —` → `,`; `, by construction rather than by result` → `` | Deletes 'by construction rather than by result', a real precision about why the coverage penalty is structural. |
| 17 | **KEEP ORIGINAL** | not located | paragraph deleted | Deletes an unresolved AUTHOR QUERY block (AD-01/AD-08, attribution of the twelve-gene set). An open author decision must not be erased silently. |
| 18 | **KEEP ORIGINAL** | plos_overlay | ` rather than biology — w` → `. W` | Deletes 'rather than biology', the identifier-artefact contrast. |
| 19 | **KEEP ORIGINAL** | canonical, plos_overlay | `, and we report it as such rather than as a negative finding` → `` | Deletes 'we report it as such rather than as a negative finding'. Untestable must stay distinct from tested-and-not-significant; protected fact. |
| 20 | **KEEP ORIGINAL** | canonical, plos_overlay | ` — rather than sequence-level motif matches` → `` | Deletes 'rather than sequence-level motif matches'. Motif matches establish no mechanism; protected fact. |
| 21 | **KEEP ORIGINAL** | canonical | paragraph deleted | Deletes the reference-verification provenance note. |

## The six safe to adopt

Edits 1, 6, 7, 11, 12 and 15 — all meaning-preserving conversions of
"rather than X" to ", not X" or straightforward deletions of rhetorical
padding. Edit 15 additionally needs its em-dash pair rebalanced.

## Status

The author-edited `.docx` is preserved byte-identical at
`manuscript_plos_one_AUTHOR-EDITED.docx`. The tracked build artefact in
`results/revised/manuscript_reconstruction/plos_one/` is left exactly as the
author left it and is deliberately **not** staged, so nothing is overwritten
and nothing is committed as though it were build output.

Until the adopted wording is in the markdown source, **any rebuild of the
journal variants will discard all 21 edits.**

