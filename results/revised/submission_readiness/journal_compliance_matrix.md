# Journal compliance matrix

Requirements re-checked against the publishers' own pages. **All retrievals
28 November 2026** unless stated. Where a page could not be read, the item is
marked NOT VERIFIED rather than inferred, and an absent declaration is never
read as a negative declaration.

Measured manuscript properties, for comparison against each limit:

| | NARGAB | Sci Reports | PLOS ONE |
|---|---:|---:|---:|
| title | 20 words / 165 chars | 17 words / 139 chars | 22 words / 186 chars |
| abstract | 301 words | 194 words | 297 words |
| main text (excl. abstract, Methods, refs, legends) | 4,997 | 4,248 | 4,880 |
| Methods | 1,038 | 1,038 | 1,038 |
| references | 32 | 32 | 32 |
| main figures / tables | 7 / 7 | 7 / 7 | 7 / 7 |

---

## 1. NAR Genomics and Bioinformatics

Sources: `academic.oup.com/nargab/pages/author-guidelines`,
`.../scope_and_criteria`, `.../General_Instructions`.

| # | Requirement | Official position | Our status |
|---|---|---|---|
| 1 | Article type eligible | Article types are **Standard Paper**, Application Note (≤3,000 words, 3 figs/tables, 30 refs), Methods Paper, Methods and Benchmark Survey, Opinion. Standard Papers "establish a novel result within the scope of the journal" | **PASS** — Standard Paper. Application Note is excluded (we have 7 figures and 32 references); Methods Paper is excluded honestly, since we present no new method | 
| 2 | Word / abstract limits | **No word or abstract limit is stated** for Standard Papers on any page retrieved | **PASS by absence** — but confirm with the editorial office. 301-word abstract is unconstrained as far as can be verified |
| 3 | Required sections and order | Methods, Acknowledgements, Author Contributions and Data Availability are each mandatory | **PARTIAL** — Methods ✓, Author Contributions ✓, Data Availability ✓; **Acknowledgements is a placeholder** awaiting author text |
| 4 | Abstract structure | Not specified on any page retrieved | **NOT VERIFIED** — currently unstructured |
| 5 | Figure format / resolution | **300 dpi at final reproduction size** | **NOT VERIFIED** — the 7 PNGs were not checked for dpi; see action A-03 |
| 6 | Reference style | NAR style: numbered, *et al.*, year, italic journal, volume, pages, DOI where available | **PARTIAL** — numbered and complete, but not restyled to NAR format |
| 7 | Data availability | Mandatory statement; "publicly release all **data** … as a condition of publication" | **PASS** — GEO accessions in Table 1; derived outputs supplied |
| 8 | Code availability / open source | Strict open-source policy; "publicly release all … **software code** underlying any published paper **as a condition of publication**" | **FAIL** — 113 of 124 code files unpublished. This is the blocker |
| 9 | Ethics / consent | Methods must carry ethical-approval details | **PASS** — secondary analysis of public de-identified data; approval held by the original studies |
| 10 | Funding / competing interests / contributions | Author Contributions mandatory | **PARTIAL** — contributions present but AD-02 unresolved; funding and competing interests are "unchanged from the submitted manuscript", i.e. **not drafted here** |
| 11 | AI-use disclosure | AI tools "do not qualify as authors"; AI use "should be disclosed **both in cover letters to editors and in the Methods or Acknowledgements section**" | **FAIL** — our disclosure sits in a Statements block, not in Methods or Acknowledgements, and no cover letter exists. **AD-03 is now answerable** |
| 12 | Supplementary material | Separate file, **preferably PDF**, not typeset, published as submitted | **PARTIAL** — we supply an XLSX workbook and PNGs, not a single PDF |
| 13 | Mandatory checklist / form | None found | **NOT VERIFIED** |

## 2. Scientific Reports

Sources: `nature.com/srep/author-instructions/submission-guidelines`,
`nature.com/srep/journal-policies/editorial-policies`.

| # | Requirement | Official position | Our status |
|---|---|---|---|
| 1 | Article type eligible | single Article type; publishes technically sound work "irrespective of perceived impact" | **PASS** |
| 2 | Word / abstract limits | title ≤20 words, one sentence; abstract ≤200 words, **unstructured**, no references or figures; main text ≤4,500 words excluding abstract, Methods, references and figure legends; ideally ≤11 typeset pages | **PASS** — 17 words / 194 words / 4,248 words. Note the PDF is **19 pages**, above the 11-page guidance, though that is "ideally" |
| 3 | Required sections and order | Introduction, Results (with subheadings), Discussion (**without** subheadings), Methods, References, Acknowledgements, Author contributions, Data availability (**mandatory**), Additional Information incl. Competing Interests, Figure legends (≤350 words each) | **PASS** on order and structure (verified, §4 of the QA report) |
| 4 | Abstract structure | unstructured | **PASS** |
| 5 | Figure format / resolution | Not retrieved | **NOT VERIFIED** |
| 6 | Reference style | ≤60 references, "not strictly enforced" | **PASS** — 32 |
| 7 | Data availability | **mandatory** section | **PASS** present |
| 8 | Code availability | expected to be available; less absolute than NARGAB | **PARTIAL** — statement asserts availability that is not yet true |
| 9 | Ethics / consent | declarations required | **PASS** — secondary public-data analysis declared |
| 10 | Funding / competing / contributions | Author Contribution Statement required | **PARTIAL** — same AD-02 gap; funding and competing interests not drafted |
| 11 | AI-use disclosure | LLMs "do not currently satisfy authorship criteria"; LLM use "should be properly documented in the **Methods** section" | **FAIL** — ours is in Statements, not Methods |
| 12 | Supplementary material | Supplementary Information supported | **PASS** |
| 13 | Mandatory checklist / form | None found | **NOT VERIFIED** |

## 3. PLOS ONE

Sources: `journals.plos.org/plosone/s/submission-guidelines`,
`.../s/criteria-for-publication`, `.../s/ethical-publishing-practice`.

| # | Requirement | Official position | Our status |
|---|---|---|---|
| 1 | Article type eligible | Research Article; "we consider negative and null results"; impact and novelty are **not** criteria | **PASS** — the strongest article-type fit of the three |
| 2 | Word / abstract limits | full title ≤250 characters, sentence case; short title ≤100 characters; abstract ≤300 words, non-structured, no citations; **no main-text limit** | **PASS** — 186 chars / 297 words |
| 3 | Required sections and order | Title page, Abstract, Introduction, then Materials and Methods, Results, Discussion, Conclusions (optional); then Acknowledgments, References, Supporting information captions | **PASS** on order (verified) |
| 4 | Abstract structure | non-structured | **PASS** |
| 5 | Figure format / resolution | PLOS has specific figure requirements (TIFF/EPS, dimension and resolution rules) | **NOT VERIFIED** — not retrieved; our figures are PNG, which may not comply. See action A-03 |
| 6 | Reference style | PLOS numbered style (Vancouver-like) | **PARTIAL** — numbered, not restyled |
| 7 | Data availability | **mandatory**; data "should be deposited in an appropriate public repository" at submission, with DOIs or accession numbers; "failure to comply with community standards may result in rejection" | **PARTIAL** — GEO accessions satisfy the primary data; the derived outputs have **no DOI** |
| 8 | Code availability | expected under the same policy | **PARTIAL** — same unpublished-revision gap |
| 9 | Ethics / consent | statement required | **PASS** |
| 10 | Funding / competing / contributions | funding statement naming each funder and grant number **or** an explicit statement of no specific funding; CRediT contributor roles at submission | **PARTIAL** — funding not drafted; CRediT marked "unsure" by the authors (AD-02) |
| 11 | AI-use disclosure | "Any AI use to generate or revise content … must be clearly disclosed" in "a dedicated section of the Methods, in the Acknowledgement section, or in the relevant figure legend(s)"; AI cannot be an author | **FAIL** — ours is in Statements |
| 12 | Supplementary material | Supporting Information with captions after References | **PARTIAL** — captions exist as figure legends/table notes but are not formatted as PLOS SI captions |
| 13 | Mandatory checklist / form | PLOS uses a submission form including CRediT roles and the Data Availability Statement | **NOT VERIFIED** in detail |

---

## 4. Cross-cutting findings

**F-1. The AI-use disclosure is in the wrong section for all three journals,
and AD-03 is now answerable.** Every one of the three requires disclosure in
**Methods** (NARGAB also accepts Acknowledgements and additionally requires it
in the cover letter; PLOS also accepts Acknowledgements or a figure legend).
Our disclosure sits in a Statements block marked as a journal-neutral
placeholder. The authors' recorded choice — "use the journal's required form of
words" — can now be executed: the requirement is known for all three.

**F-2. Figure format and resolution is unverified for every journal.** NARGAB
requires 300 dpi at final size; PLOS has format rules that PNG may not meet.
Our figures are PNGs whose dpi was never measured. This is a real, unassessed
compliance risk and the one technical item that could force figure
regeneration.

**F-3. Funding and competing interests are not drafted in any version.** Both
carry "*(Unchanged from the submitted manuscript.)*". All three journals
require positive statements, and PLOS requires either named funders or an
explicit declaration of none. **This audit must not invent either**, so it is
listed as author information required.

**F-4. Reference style is journal-neutral in all three.** Numbered and
complete, but not restyled to NAR, Nature or PLOS format. Low effort,
genuinely outstanding.

**F-5. Supplementary packaging differs per journal.** NARGAB prefers a single
PDF; PLOS wants Supporting Information with its own caption convention. The
current XLSX + PNG set is journal-neutral.
