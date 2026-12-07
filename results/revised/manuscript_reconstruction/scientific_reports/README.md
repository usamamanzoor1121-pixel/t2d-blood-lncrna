# Scientific Reports — submission set

Built by `scripts/manuscript/build_journal_manuscripts.py` from
`docs/manuscript_revised.md` plus the journal overlay at
`docs/journal_variants/scientific_reports/overlay.md`. Nothing here is
hand-edited.

**One study, adapted presentation.** Methods, Results, Limitations,
figure legends, table notes and references are carried through
verbatim from the canonical manuscript, so no number and no
limitation differs from it or from the other variants. Only the
title, abstract, introduction, discussion, conclusions, statements
and section order are journal-specific.

**Limits enforced at build time:** {'title_words': 20, 'abstract_words': 200, 'main_text_words': 4500, 'references': 60}.
Title <=20 words; abstract <=200 words unstructured; main text <=4,500 words excluding abstract, Methods, references and figure legends; references <=60.

**Verification.** The build re-runs the full numerical gate against
this variant: 87 of 87 claims traced. `tests/test_journal_variants.py`
asserts the shared content is identical across variants.

**NOT SUBMITTED, AND NOT READY TO SUBMIT.** See the author-action
notes in the Statements section: public release of the analysis code
and data is outstanding, AD-02 authorship is unresolved, and the
AI-use disclosure awaits the journal's required wording.
