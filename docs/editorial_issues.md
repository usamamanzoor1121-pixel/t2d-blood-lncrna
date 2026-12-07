# Editorial issues — verification against the reviewed manuscript

Date: 2026-11-11. Addresses review item 10's editorial list ("duplicated
affiliations, typos ('1kachenko', 'publically'), inconsistent reference
numbering"), plus additional defects found while verifying them.

File examined: `Manuscript-FINAL (2).docx` (the copy the author placed in the
project root on 2026-11-11, 849 KB, 89 paragraphs, 3 tables). Verification method:
text extracted from **the complete OOXML package**, not just `document.xml`'s
paragraph runs — i.e. tables, headers, footers, footnotes/endnotes and text-box
content were all searched — so a negative result below means genuinely absent, not
merely "not in the body text."

Cross-checked against the three other copies on this machine
(`Manuscript-FINAL.docx`, `Manuscript-FINAL (1).docx`,
`(02)Manuscript_FINAL 02-10-26.docx`).

## Review item 10's named issues

| Named issue | Verification result | Action |
|---|---|---|
| Typo **"1kachenko"** | **Not found** — 0 occurrences in `Manuscript-FINAL (2).docx` anywhere in the OOXML package, and 0 occurrences in any of the three other copies on this machine. "Tkachenko" is spelled correctly in all 13 of its occurrences. | **Needs author input**: either the reviewed copy was a different export (e.g. a PDF, where a rendering/font-substitution artifact could make "T" read as "1"), or this was fixed before the current copy was saved. Not silently dismissed — flagged for the author to confirm which file Dr. Medvedeva read. No change made, because there is nothing to change in the file we have. |
| Typo **"publically"** | **Confirmed** — exactly 1 occurrence, in the Introduction: "...a newly created discovery cohort (GSE280402) along with seven other **publically** available data sets..." (The same manuscript correctly uses "publicly" in 4 other places, so this is an isolated inconsistency.) | Fix to "publicly" in the revised manuscript. |
| **Duplicated affiliations** | **Not found** in this copy — the affiliation block is a single line, each institution appearing exactly once: "1Jinnah Sindh Medical University, 2Lahore College for Women University, 3Muhammad Bin Zaid University of Artificial Intelligence." Each institution name occurs exactly once in the entire package. | **Needs author input**, same reasoning as "1kachenko". Note the older `(02)Manuscript_FINAL 02-10-26.docx` has a materially different, multi-line author/affiliation block — the duplication may have existed there. |
| **Inconsistent reference numbering** | **Confirmed, and diagnosed precisely** — see below. | Fix in the revised manuscript. |

## The reference-numbering defect, precisely

The bibliography contains two *different* numbering sequences that collide:

1. Two **hand-typed** entries in `Normal` paragraph style, placed before the
   generated bibliography:
   - "**4.** NCBI Gene Expression Omnibus. GSE154881. ..."
   - "**5.** NCBI Gene Expression Omnibus. GSE153315. ..."
2. The **EndNote-generated** bibliography (`EndNote Bibliography` style), numbered
   1–14, which independently assigns:
   - "**4.** Xiang Z-Y, et al. Changes and related factors of blood CCN1 levels in diabetic patients. *Front Endocrinol* 2023."
   - "**5.** Zhu H, et al. Shared and specific biological signalling pathways for diabetic retinopathy, peripheral neuropathy and nephropathy... 2022."

So numbers **4** and **5** each denote two different sources. The in-text and
Table 1 citations are internally consistent with the *EndNote* numbering
(GSE221521→[4]=Xiang, GSE185011→[5]=Zhu, GSE184050→[6]=Chen, GSE181143→[7]=Queiroz,
GSE114192→[8]=Eckold — each correctly matching that cohort's source study), which
means the two hand-typed GEO-accession entries are the stray ones. They exist
because GSE154881 and GSE153315 have no linked peer-reviewed publication (correctly
noted in Table 1's own Source column as "GEO only, no linked publication") and were
therefore cited by accession outside EndNote's reference manager.

**Fix**: move the two accession-only citations into the managed reference list so
they receive unique numbers (15 and 16, or wherever the revised reference order puts
them), and update Table 1's Source column to cite them by those numbers instead of
the current free-text "GEO only, no linked publication". This also resolves the
mismatch whereby Table 1 cites sources [4]–[8] but references [1]–[3] and [9]–[14]
are never cited from Table 1 at all.

## Additional defects found during verification (not in the review's list)

1. **Mojibake in reference 10** (Welch 1947): renders as
   `The generalization of 'STUDENT'S'problem` with corrupted smart-quote
   characters and a missing space before "problem". Correct title: *"The
   generalization of 'Student's' problem when several different population
   variances are involved."*
2. **Typo inside reference 10**: "population **varlances**" should be
   "population **variances**" (an l-for-i substitution, consistent with an
   OCR-sourced reference import — possibly the same mechanism behind the
   "1kachenko" the reviewer saw).
3. **Reference 9 is mis-cited**: the manuscript cites "[9] Anders S, Huber W.
   *Differential expression analysis for sequence count data.* Nature Precedings
   2010" for DESeq-style median-of-ratios normalisation. The Nature Precedings item
   is a preprint stub; the canonical citation is Anders & Huber, *Genome Biology*
   11:R106 (2010). Should be corrected to the journal version.
4. **Abstract run-together sentence**: "...a biologically logical,
   hypothesis-generating patternAll three Wang et al. panel transcripts could be
   matched..." — missing sentence break ("pattern." + "All three"). Also, the
   sentence as written says "**All three** Wang et al. panel transcripts could be
   matched to known genes (CHCHD2, GRINA)" — which contradicts both the manuscript's
   own Results §3.5 and its Conclusions, where only **two** of the three are
   mappable and MSTRG.90147.1 explicitly is not. This is a factual error in the
   abstract, not merely a typo, and is the single most important editorial fix in
   this list.
5. **Section 2.3 heading is not a heading**: "2.3 Normalisation and differential
   expression" is `Normal`-styled body text while 2.1/2.2/2.4/2.5/2.6/2.7 are all
   `Heading 2`. Cosmetic, but it breaks the document's navigation/outline.

## Status

All of the above are text-level fixes to be applied during the manuscript rewrite
(Stage 10), not now — the revised manuscript will be written from the actual
revised results, and applying editorial fixes to a draft that is about to be
substantially rewritten would be wasted effort. This document is the checklist that
rewrite must satisfy.

Two items (**"1kachenko"**, **duplicated affiliations**) cannot be actioned without
the author confirming which copy Dr. Medvedeva reviewed, since they are verifiably
absent from every copy available here.
