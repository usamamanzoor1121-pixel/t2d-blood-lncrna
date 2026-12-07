# Cross-journal consistency

Three journal manuscripts must read as three presentations of the same completed
research, not as three analytical versions of it. This report shows what is
identical across them, what legitimately differs, and how each is enforced.

---

## 1. How the variants are produced

The variants are **generated, not maintained**. Each is assembled from two
sources:

| Source | Content | Shared or per-journal |
|---|---|---|
| `docs/manuscript_revised.md` | Methods, Results, Limitations, figure legends, table notes, references | carried through **verbatim** |
| `docs/journal_variants/<slug>/overlay.md` | title, abstract, keywords, introduction, discussion, conclusions, statements | **per journal** |

`scripts/manuscript/build_journal_manuscripts.py` performs the assembly, applies
each journal's section order, renumbers headings once, enforces each journal's
verified limits, and then **re-runs the full numerical gate against the built
variant**.

The consequence that matters here: a number cannot differ between variants
because no variant owns a number. Every reported value lives in canonical
Methods or Results and is copied, not re-typed.

## 2. What is identical — verified, not assumed

`tests/test_journal_variants.py` section 2 compares each shared section of each
built variant against the canonical, after normalising section numbering (which
legitimately differs because Scientific Reports orders Methods last). All 15
comparisons pass:

| Section | nargab | scientific_reports | plos_one |
|---|---|---|---|
| Methods | identical | identical | identical |
| Results | identical | identical | identical |
| Figure legends | identical | identical | identical |
| Table notes | identical | identical | identical |
| References | identical | identical | identical |

Word counts of the shared body, for scale: Methods 955, Results 3,410, figure
legends 714, table notes 102, references 1,065.

The references section is byte-identical across all four documents without any
normalisation (sha256 `f18df35f8e43…`), which is the strongest form of the
check — the other four need section-number normalisation only because the
journals number sections differently.

## 3. What legitimately differs

Permitted by the brief (Part 7) and required by the journals.

| Dimension | NARGAB | Scientific Reports | PLOS ONE |
|---|---|---|---|
| Section order | Intro, Methods, Results, Discussion, Conclusions | Intro, **Results, Discussion, Methods** | Intro, **Materials and Methods**, Results, Discussion, Conclusions |
| Limitations | own section (§4.1) | **folded into the Discussion** | own section |
| Title | 20 words / 165 chars | 17 words / 139 chars | 22 words / 186 chars |
| Abstract | 301 words | **194 words** | 299 words |
| Main text | 4,663 words | 4,191 words | 4,549 words |
| References | 32 | 32 | 32 |
| Enforced limits | none published | title ≤20 w, abstract ≤200 w, main text ≤4,500 w, refs ≤60 | title ≤250 chars, abstract ≤300 w, running head ≤100 chars |
| Limit compliance | within every verified limit | within every verified limit | within every verified limit |

The Scientific Reports abstract is the shortest because its 200-word limit is
the binding constraint. It omits the two exploratory findings (granule
enrichment, promoter motifs) entirely rather than compressing their
qualifications — omission cannot overstate, whereas a compressed qualification
can. Both findings remain in full, with their denials, in that variant's
Discussion and Limitations.

## 4. What must NOT differ, and does not

| Must not differ | Enforced by | Result |
|---|---|---|
| study design | shared Methods carried verbatim | identical |
| analytical methods | shared Methods carried verbatim | identical |
| numerical results | shared Results + gate re-run per variant | **87 of 87** in each of the three |
| scientific interpretation | §5 below | no variant stronger than canonical |
| limitations | `test_journal_variants` §5, extracted from the canonical at run time | **15 of 15** in all three |
| evidential strength | `test_journal_variants` §6–7 | no overclaim in any variant |
| the 17 named scientific facts | `check_preserved_facts.py` | **17 of 17** in all four documents |
| absence of revision narrative | `scan_historical_language.py` | **0 findings** in all four |

## 5. Interpretation: the variants are differently worded, not differently strong

The three Discussions open on the same finding in the same terms — "**The
negative result is robust.** Under the published criterion no gene reaches FDR
significance — before or after identifier harmonisation, with or without the
PBMC cohort, and in every variant of the criterion tested" — and each continues
by interpreting results, not development history.

Where they diverge is emphasis, matched to each journal's scope:

- **NARGAB** leads on the methodological finding (replication criteria differ
  measurably in error behaviour), which is the journal's stated interest in
  reproducibility.
- **Scientific Reports** leads on where the apparent signal comes from, and is
  the most compressed throughout.
- **PLOS ONE** pairs the signal-provenance finding with the calibration-is-not-
  FDR-control distinction in its own subheading.

All three end on the same conclusion and the same denial: these data do not
establish a robust, independently replicated lncRNA biomarker signature for T2D
in whole blood, and the moderately stable subset is not independently
replicated.

`test_journal_variants.py` section 6 asserts directly that no conclusion is
stronger in any variant than in the canonical, and section 7 that no overclaim
removed by an earlier editorial stage has reappeared.

## 6. Overlay edits applied in this reconstruction

Seventeen of the 54 manuscript edits landed in overlays, because the Discussion,
Conclusions and declarations are overlay-owned. Distribution:

| Document | Edits touching it |
|---|---:|
| canonical `docs/manuscript_revised.md` | 36 |
| PLOS ONE overlay | 11 |
| NARGAB overlay | 9 |
| Scientific Reports overlay | 9 |

(Counts exceed 54 because several edits apply the same correction to more than
one file.)

Two overlay edits deserve naming:

- **`N-54`** — Scientific Reports folds Limitations into its Discussion, so its
  overlay carries its own copy of the 15-item list. When canonical Limitation 13
  was reworded (`N-50`), this copy was updated in the same pass to stay
  word-for-word identical. Without that, the two copies would have drifted
  silently, since the builder does not carry a section the overlay owns.
- **`N-44`, `N-45`** — the Conclusions sentence "the promoter-motif
  interpretation **offered previously** is not supported" was ambiguous: a reader
  could take "previously" as the authors' own earlier draft. It refers to the
  prior published meta-analysis, and now says so. Applied to the canonical and
  to the two overlays that carry a Conclusions section; Scientific Reports has
  none.

## 7. The built artefacts

All current, all validated.

| Variant | Markdown | DOCX | PDF | Gate |
|---|---|---|---|---|
| NARGAB | current | 61,133 bytes | 21 pp | 87/87 |
| Scientific Reports | current | 58,670 bytes | 19 pp | 87/87 |
| PLOS ONE | current | 61,019 bytes | 21 pp | 87/87 |

Markdown artefacts in every rendered document: **zero**. Limitation 13 renders
as a single correctly indented numbered item in all four documents, which is the
renderer fix described in the editorial assessment.

NARGAB's `.docx` was briefly blocked by two `WINWORD` processes holding it open;
the lock was left untouched and reported rather than deleted, and once Word was
closed the file was rebuilt and re-rendered. Its PDF text layer confirms the
result directly: the phrases "preregist", "original analysis" and "revised
synthesis" that the stale render contained are now absent, and the
reconstruction's own phrasings are present.

## 8. Reproducing this report's checks

```bash
python scripts/manuscript/build_journal_manuscripts.py     # builds + gates all three
python tests/test_journal_variants.py                      # 108 checks
python scripts/manuscript/check_preserved_facts.py         # 17 facts x 4 docs
python scripts/manuscript/scan_historical_language.py       # 0 findings
```
