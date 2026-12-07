# Historical-language audit (Part 6)

A manuscript-wide semantic audit of the canonical manuscript and the three
journal overlays, run before any text was changed. Keyword matching located
candidates; every candidate was then read in context and classified, because
the same word can carry development history in one sentence and ordinary
science in the next.

**Classification used.** `REMOVE` internal revision commentary; `REWRITE`
scientific information expressed as development history; `RETAIN` legitimate
methodology or limitation; `INVESTIGATE` unclear on first reading.

## 1. What the audit found

**49 passages**, distributed as:

| Document | Passages |
|---|---:|
| canonical | 15 |
| NARGAB overlay | 12 |
| PLOS overlay | 14 |
| SciRep overlay | 8 |
| **total** | **49** |

By section. The heaviest concentrations are NOT the Methods, where the brief's
example sat:

| Section | Passages |
|---|---:|
| DISCUSSION | 10 |
| STATEMENTS | 10 |
| INTRODUCTION | 4 |
| CONCLUSIONS | 4 |
| ABSTRACT | 3 |
| Abstract | 2 |
| 5. Conclusions | 2 |
| Figure legends | 2 |
| KEYWORDS | 2 |
| 1. Introduction | 1 |
| 2.8 Stability, enrichment and motif analysis | 1 |
| 2.9 Reproducibility | 1 |
| 3.8 The replication criterion has no universally optimal setting | 1 |
| 3.10 Motif analysis: exactly reproduced, biologically unsupported | 1 |
| 3.11 Literature panels | 1 |
| 4. Discussion | 1 |
| 4.1 Limitations | 1 |
| Statements | 1 |
| TITLE | 1 |

By triggering term:

| Term | Occurrences |
|---|---:|
| `reanalysis` | 14 |
| `correction` | 12 |
| `the original analysis` | 9 |
| `prespecified` | 7 |
| `committed` | 5 |
| `re-analyses` | 3 |
| `revision` | 3 |
| `re-analysis` | 2 |
| `pre-specified` | 2 |
| `reanalysed` | 2 |
| `the original single-method` | 1 |
| `the original promoter` | 1 |
| `the original top-ranked` | 1 |
| `corrected` | 1 |
| `the original run` | 1 |

## 2. The two senses of "original", separated

The most important distinction in this audit. The manuscript used the word for
two different things that need opposite treatment:

| Sense | Status | Treatment |
|---|---|---|
| The **published prior meta-analysis** (Tkachenko et al. 2025, ref [1]) that this study assesses | ordinary science | RETAIN, renamed to *published* or *prior* for clarity |
| The **authors' own earlier run** of their own analysis | development history | REMOVE |
| The **source GEO studies** ("consent was obtained by the original studies") | ordinary science | RETAIN unchanged |
| The **`00-05_*.py` / `main.nf` pipeline phase** | ordinary engineering | RETAIN, renamed by what it is |

A keyword pass would have damaged the first, third and fourth while cleaning the
second. Every occurrence was therefore read.

## 3. Disposition of every manuscript passage

Grouped by document. Edit ids are the keys of `change_manifest.csv` and
`edits.json`. Canonical Methods, Results, Limitations, figure legends, table
notes and references are carried into all three variants verbatim by the
builder, so a canonical edit propagates to every variant automatically; the
overlay rows below are the Title, Abstract, Introduction, Discussion,
Conclusions and Statements that each journal owns.

### 3.1 canonical manuscript — 36 edits

| Edit | Section | Passage as it stood | Problem and required action | Final disposition |
|---|---|---|---|---|
| `N-01` | 2. Methods (preamble) | The original analysis and the revision are distinguished throughout. Each revision stage's design was committed to version control before that stage's results existed, so the ordering is independentl… | The paragraph described the project's own development chronology and defended the independence of successive revisions, neither of which explains the study. Replaced with the study type, the scope of… | **REMOVE+REWRITE** — This is a secondary analysis of primary expression data from public cohorts; no new samples were generated and no experimental validation was performed. The pr… |
| `N-02` | 2.2 Differential expression | The original analysis used Welch's t-test [10] alone. The revision adds DESeq2 [9,18], edgeR [19] and limma-voom [20] — reference [9] being the negative-binomial count model from which DESeq2 derives. | Stated the method set as an increment over an earlier attempt. Now states the method set used. | **REWRITE** — Four differential-expression methods were applied where the data permit: Welch's t-test [10], DESeq2 [9,18], edgeR [19] and limma-voom [20] — reference [9] bei… |
| `N-03` | 2.8 Stability, enrichment and motif analysis | Promoter motif analysis was reproduced exactly by executing the original code, then re-analysed with the statistics it lacked: dinucleotide-preserving shuffles [29] of the same promoters and 200 real… | Described the analysis as a reproduction of earlier code plus the statistics that code lacked. Now describes the two background models, the correction and the coordinate source directly. | **REWRITE** — Promoter motif analysis was performed against two background models: dinucleotide-preserving shuffles [29] of the same promoters, and 200 real promoters of who… |
| `N-04` | 2.9 Reproducibility | Dependencies are pinned. The original motif step additionally depended on live Ensembl REST [13] queries whose sequences were not archived; the revision commits those sequences so the step now reprod… | Explained what an earlier version of the step did and what the revision changed. Now states the present arrangement. | **REWRITE** — Dependencies are pinned. Promoter sequences are committed alongside the code, so the motif step runs offline without live Ensembl REST [13] queries. Determinis… |
| `N-05` | 2.9 Reproducibility | The numerical claims checked by our validation gate are linked to the version-controlled outputs they derive from in a claim-audit table (`results/revised/stage14/claim_to_evidence_audit.tsv`), which… | Described the project's internal validation machinery — a gate, a claim-audit table and a traced-claim count. That is an internal audit procedure, not a method of the study. The substantive point (re… | **REMOVE** — (removed) |
| `N-06` | 1. Introduction | The present version additionally asks a third question, which the review that prompted this revision made unavoidable: **how much of any apparent answer survives changing the analytical choices?** Mu… | Attributed the study's main question to a review of an earlier version of the manuscript. The question stands on its own; its provenance in the project's review history is not part of the science. | **REWRITE** — A third question follows from the first two, and is this paper's main contribution: **how much of any apparent answer survives changing the analytical choices?… |
| `N-07` | 3.5 Identifier handling | Two of the original analysis's highest-ranked genes were artefacts. | Framed the finding as a correction to an earlier ranking. The finding is that these two genes are identifier artefacts, which is what the sentence now says. | **REWRITE** — Two genes that rank among the highest before harmonisation are identifier artefacts. |
| `N-08` | 3.5 Identifier handling | The disposition of every candidate named in the original analysis follows from this and from the stability analysis (Table 4). | Organised the result around what an earlier analysis had named. The candidates are prior proposals in the literature and in earlier work generally; the result is their disposition here. | **REWRITE** — Table 4 gives the disposition of each previously proposed candidate gene under this analysis, combining identifier resolution with the stability assessment. |
| `N-09` | 3.5 Identifier handling | are all evaluable in the revised whole-blood meta-analysis and **not significant** in it. | "revised" distinguished this analysis from an earlier one; there is only one analysis in the paper. | **REWRITE** — are all evaluable in the whole-blood meta-analysis and **not significant** in it. |
| `N-10` | 3.10 Motif analysis | The original promoter scan **reproduces exactly**: all 90 published rows, with identical scores and identical positions, by executing the original code. | Presented the result as a reproduction of the project's own earlier code. The methodological point — that the no-background procedure is exactly what produces those 90 rows — is retained and is what … | **REWRITE** — A motif scan applying no background model yields **all 90 published rows** of the previously reported promoter association, with identical scores and identical… |
| `N-11` | 3.10 Motif analysis | The reproduction also shows what the procedure was. It applied no background set, no null model, no p-value and no multiple-testing correction, so it could not establish over-representation. | "The reproduction also shows" framed the characterisation as a finding about an earlier analysis. It is a property of the procedure. | **REWRITE** — That procedure applies no background set, no null model, no p-value and no multiple-testing correction, so it cannot establish over-representation. |
| `N-12` | 3.10 Motif analysis | Re-analysed with backgrounds, the result inverts by background: | "Re-analysed" implied a second pass over earlier work. | **REWRITE** — With backgrounds applied, the result inverts according to which background is used: |
| `N-13` | 3.10 Motif analysis | The exact reproduction of the original scan is Table S5 and the transcription-factor evidence Table S6. | Referred to the table as a reproduction of an earlier scan; it is the no-background scan. | **REWRITE** — The no-background scan is tabulated in Table S5 and the transcription-factor expression evidence in Table S6. |
| `N-14` | 3.11 Literature panels | All figures in this subsection are from the **revised** whole-blood analysis under the published criterion, which is the like-for-like comparison with the original. The original eight-cohort analysis… | This paragraph existed to reconcile the present values against those of an earlier eight-cohort analysis of the same data by the same authors. That is a comparison between internal analytical iterati… | **REMOVE+REWRITE** — All figures in this subsection are from the whole-blood analysis under the published criterion. No gene in either panel reaches FDR significance under that cri… |
| `N-15` | 4. Discussion | **What the original analysis established.** Its central negative result is correct and survives every reanalysis we applied: under the published criterion no gene reaches FDR significance, before or … | Opened the Discussion by appraising an earlier analysis rather than interpreting the study's findings. The three scientific points are retained and stated as findings of this study. | **REWRITE** — **The negative result is robust.** Under the published criterion no gene reaches FDR significance — before or after identifier harmonisation, with or without t… |
| `N-16` | 4. Discussion | **What did not survive.** Three things. Harmonising identifiers changed the candidate list, and two of the originally top-ranked genes proved to be identifier artefacts rather than biology — which is… | "What did not survive" organised the Discussion around what an earlier analysis got wrong. The paragraph now reports where the apparent signal originates. | **REWRITE** — **Where the apparent signal comes from.** Three findings bear on this. Harmonising identifiers changes the candidate list, and two genes that rank highly befor… |
| `N-17` | 4. Discussion | We cannot distinguish altered transcription within a cell type from an altered mixture of cell types, and neither could the original analysis. | The clause compared this study's limitation with an earlier version's. The limitation is the study's own and is unchanged. | **REWRITE** — We cannot distinguish altered transcription within a cell type from an altered mixture of cell types. |
| `N-18` | Statements (data and code availability) | **The analyses reported in this revision are not yet in that public repository.** All revised code, per-cohort differential-expression results, meta-analysis tables, deconvolution output, stability a… | Described the holdings as those of a "revision branch" and as "re-analyses", framing availability in terms of the project's development. Now states what is held and where. Absorbs the substantive poi… | **REWRITE** — **The analysis code and outputs for the work reported here are not yet in that public repository.** The per-cohort differential-expression results, meta-analys… |
| `N-19` | References (preamble) | *Entries 1–14 are the submitted manuscript's own references, carried forward and renumbered consistently (the submitted version numbered two entries "4." and two "5."). Entries 15–29 were added by th… | The preamble was reference bookkeeping for the revision — which entries the earlier submission had, which the revision added, and how the earlier submission had misnumbered two. None of that belongs … | **REMOVE+REWRITE** — *Author lists, titles, journals, years and pagination were verified against Europe PMC records; entries identified by accession or portal version carry an acce… |
| `N-20` | Abstract (Methods) | Beyond the original single-method design we added four differential-expression methods where the data permit, HGNC identifier harmonisation before any cross-cohort comparison, minimum detectable effe… | The Abstract described the method set as an addition to an earlier single-method design, and the motif work as a re-analysis. Both framed the study as a revision. The method list is unchanged. | **REWRITE** — The analysis applies four differential-expression methods where the data permit, HGNC identifier harmonisation before any cross-cohort comparison, minimum dete… |
| `N-21` | Abstract (Results) | Two of the original top-ranked candidates were identifier artefacts. | Identified the genes by their rank in an earlier analysis. The finding is that they are symbol-vintage artefacts, which is what the sentence now states. | **REWRITE** — Two genes that rank highly before identifier harmonisation are artefacts of symbol vintage. |
| `N-22` | 3.9 Enrichment | No candidate from the original lncRNA-focused analysis belongs to any surviving enrichment term. | Referred to the candidate set by the analysis that produced it. The statement is about the lncRNA candidates. | **REWRITE** — None of the lncRNA candidates belongs to any surviving enrichment term. |
| `N-23` | 3.10 heading | ### 3.10 Motif analysis: exactly reproduced, biologically unsupported | A section heading advertised the reproduction of an earlier analysis. The section's finding is that the result depends entirely on the background chosen and is biologically unsupported. | **REWRITE** — ### 3.10 Motif analysis: background-dependent and biologically unsupported |
| `N-24` | Figure 7 legend | Confirmatory of the re-analysis, and negative. | "Confirmatory of the re-analysis" positioned the panel relative to an earlier analysis. Its evidential status is confirmatory and negative. | **REWRITE** — Confirmatory and negative. |
| `N-25` | 3.11 author query (AD-01 / AD-08) | The submitted manuscript attributes this > twelve-gene set to "BIRTHS" and describes it in its Conclusions as "an > established literature biomarker gene set". The acronym is never expanded and > no … | The query recited the project's version history and named an internal summary file. The unresolved question — what the set is and who should be cited for it — is retained in full; the development his… | **REWRITE** — This twelve-gene set requires an > attribution and a citation. It has been described as "an established > literature biomarker gene set", but the acronym used … |
| `N-30` | Abstract (Results) | The original promoter motif scan reproduced exactly (90 of 90 rows), yet **no motif is enriched relative to real promoters** after correction, and two of the four implicated transcription factors are… | The Abstract reported the exact reproduction of an earlier scan. The finding is that motif significance depends entirely on the background used, which is what the sentence now says. No number changed. | **REWRITE** — A promoter motif scan applying no background model returns 90 motif–gene pairs, yet **no motif is enriched relative to real promoters** once a background and m… |
| `N-37` | Statements (author query AD-02) | not in the author list of the submitted manuscript | The query referred to the author list by the document that carried it. The unresolved question is unchanged: this contributor is not an author of record and no affiliation was supplied. | **REWRITE** — not in the author list of record |
| `N-38` | Statements (author query AD-02) | with names completed from the submitted > author list | Same reference in the canonical query block. | **REWRITE** — with names completed from the author list of record |
| `N-39` | Statements (Funding, Competing interests) | *(Unchanged from the submitted manuscript.)* | PLACEHOLDER WORDING ONLY - no declaration content is changed. The placeholder said the statement carried over unchanged from an earlier document, which is revision bookkeeping. It still says what it … | **REWRITE** — *(To be supplied by the authors.)* |
| `N-43` | Conclusions | promoter-motif interpretation offered previously is not supported once an appropriate background is used. | 'offered previously' could be read as the authors' own earlier draft. It refers to the prior published meta-analysis, and now says so. The scientific claim is unchanged. | **REWRITE** — promoter-motif interpretation reported in the prior meta-analysis is not supported once an appropriate background is used. |
| `N-46` | 3.2 heading | ### 3.2 The original null is confirmed, and is informative only for larger effects | 'The original null' reads as the authors' own earlier result. The null being confirmed is the one reported in the prior published meta-analysis, and the heading now uses the same word the rest of the… | **REWRITE** — ### 3.2 The published null is confirmed, and is informative only for larger effects |
| `N-47` | 3.5 Identifier handling | **GABPB1-AS1 is the one original candidate that the revised synthesis does return** | 'the revised synthesis' framed this study's own analysis as a revision. The synthesis in question is the fixed-effect inverse-variance synthesis (padj_fe_stratum in meta_B_lncRNA.csv.gz), so it is no… | **REWRITE** — **GABPB1-AS1 is the one previously proposed candidate that the fixed-effect synthesis does return** |
| `N-48` | 3.11 Literature panels | nominal significance** under the revised published criterion — S100A8, | The criterion is the published one; 'revised' added nothing except the suggestion of a superseded earlier application. The same paragraph already closes by naming it 'the published criterion'. | **REWRITE** — nominal significance** under the published criterion — S100A8, |
| `N-49` | 3.12 Literature panels | cannot be evaluated externally without re-running the original assembly pipeline on the original reads. | The assembly pipeline belongs to Wang et al., not to this study. Saying so removes the ambiguity without changing the methodological point. | **REWRITE** — cannot be evaluated externally without re-running that study's own assembly pipeline on its own reads. |
| `N-50` | 4.1 Limitation 13 | 13. **Six of nine original promoter sequences were not archived** by the original run and were re-fetched; the serving Ensembl release is unrecoverable. | The limitation is that the sequences were not archived when produced. That is stated directly, without 'original' standing in for an earlier version of this study. The limitation itself is unchanged … | **REWRITE** — 13. **Six of nine promoter sequences were not archived** by the run that first produced them and were re-fetched; the serving Ensembl release is unrecoverable. |
| `N-51` | Statements (data and code availability) | **Data and code availability.** The code and outputs of the **original** analysis are public at | Names the public component by what it is, matching the three journal overlays, instead of calling it the original analysis. What is and is not public is unchanged. | **REWRITE** — **Data and code availability.** The **cohort-assembly and reference-preparation pipeline** is public at |

### 3.2 NARGAB overlay — 9 edits

| Edit | Section | Passage as it stood | Problem and required action | Final disposition |
|---|---|---|---|---|
| `N-26` | Discussion (opening) | **What the original analysis established.** Its central negative result is correct and survives every reanalysis we applied: under the published criterion no gene reaches FDR significance, before or … | Every variant opened its Discussion by appraising an earlier analysis rather than interpreting the study's own findings. The three scientific points are retained and stated as findings of this study. | **REWRITE** — **The negative result is robust.** Under the published criterion no gene reaches FDR significance — before or after identifier harmonisation, with or without t… |
| `N-27` | Discussion (cell composition) | We cannot distinguish altered transcription within a cell type from an altered mixture of cell types, and neither could the original analysis. | The clause compared this study's limitation with an earlier version's. | **REWRITE** — We cannot distinguish altered transcription within a cell type from an altered mixture of cell types. |
| `N-31` | Statements (code availability) | The original analysis pipeline is public at https://github.com/usamamanzoor1121-pixel/t2d-blood-lncrna under the MIT licence, orchestrated with Nextflow (`main.nf`) with pinned dependency versions. A… | Identified the public code as "the original analysis pipeline", framing availability as a sequence of versions. It is now identified by what it does. The statement still distinguishes what is in the … | **REWRITE** — A public repository (https://github.com/usamamanzoor1121-pixel/t2d-blood-lncrna, MIT licence) holds the Nextflow-orchestrated reference-preparation and cohort-… |
| `N-33` | Statements (data availability) | enrichment and motif re-analyses | "re-analyses" labelled the outputs by their place in the project's history rather than by what they are. | **REWRITE** — enrichment and motif analyses |
| `N-37` | Statements (author query AD-02) | not in the author list of the submitted manuscript | The query referred to the author list by the document that carried it. The unresolved question is unchanged: this contributor is not an author of record and no affiliation was supplied. | **REWRITE** — not in the author list of record |
| `N-39` | Statements (Funding, Competing interests) | *(Unchanged from the submitted manuscript.)* | PLACEHOLDER WORDING ONLY - no declaration content is changed. The placeholder said the statement carried over unchanged from an earlier document, which is revision bookkeeping. It still says what it … | **REWRITE** — *(To be supplied by the authors.)* |
| `N-42` | Statements (NARGAB author-action note) | The revision code and derived outputs are presently held on a local version-controlled branch that has not been pushed to the public repository. | Same fix as N-34; the NARGAB overlay wraps this block differently so the earlier pattern did not match. The repository fact the note exists to flag is unchanged. | **REWRITE** — The analysis code and derived outputs for this study are not yet in the public repository. |
| `N-44` | Conclusions | promoter-motif interpretation offered previously is not supported once an appropriate background is used. | 'offered previously' could be read as the authors' own earlier draft. It refers to the prior published meta-analysis, and now says so. The scientific claim is unchanged. | **REWRITE** — promoter-motif interpretation reported in the prior meta-analysis is not supported once an appropriate background is used. |
| `N-52` | Discussion | changed the candidate list, and two of the originally top-ranked genes proved to | Matches the canonical Results and the other two variants; removes 'originally' as a stand-in for an earlier version of this study. | **REWRITE** — changed the candidate list, and two genes that rank among the highest before harmonisation prove to |

### 3.3 Scientific Reports overlay — 9 edits

| Edit | Section | Passage as it stood | Problem and required action | Final disposition |
|---|---|---|---|---|
| `N-26` | Discussion (opening) | **What the original analysis established.** Its central negative result is correct and survives every reanalysis we applied: under the published criterion no gene reaches FDR significance, before or … | Every variant opened its Discussion by appraising an earlier analysis rather than interpreting the study's own findings. The three scientific points are retained and stated as findings of this study. | **REWRITE** — **The negative result is robust.** Under the published criterion no gene reaches FDR significance — before or after identifier harmonisation, with or without t… |
| `N-27` | Discussion (cell composition) | We cannot distinguish altered transcription within a cell type from an altered mixture of cell types, and neither could the original analysis. | The clause compared this study's limitation with an earlier version's. | **REWRITE** — We cannot distinguish altered transcription within a cell type from an altered mixture of cell types. |
| `N-29` | Discussion (identifier finding, short form) | **What did not survive.** Harmonising identifiers changed the candidate list, and two of the originally top-ranked genes proved to be identifier artefacts rather than biology | Same framing in the shortened Scientific Reports Discussion. | **REWRITE** — **Where the apparent signal comes from.** Harmonising identifiers changes the candidate list, and two genes that rank highly before harmonisation prove to be i… |
| `N-32` | Statements (code availability) | The original analysis pipeline is publicly available at https://github.com/usamamanzoor1121-pixel/t2d-blood-lncrna under the MIT licence, orchestrated with Nextflow (`main.nf`) with pinned dependency… | Same framing as N-31 in the other two variants. | **REWRITE** — A public repository (https://github.com/usamamanzoor1121-pixel/t2d-blood-lncrna, MIT licence) holds the Nextflow-orchestrated reference-preparation and cohort-… |
| `N-33` | Statements (data availability) | enrichment and motif re-analyses | "re-analyses" labelled the outputs by their place in the project's history rather than by what they are. | **REWRITE** — enrichment and motif analyses |
| `N-34` | Statements (author-action note) | The revision code and > derived outputs are presently held on a local version-controlled branch that > has not been pushed to the public repository | An internal pre-submission note described a revision branch. It now states the repository fact it exists to flag. | **REWRITE** — The analysis code and derived > outputs for this study are not yet in the public repository |
| `N-37` | Statements (author query AD-02) | not in the author list of the submitted manuscript | The query referred to the author list by the document that carried it. The unresolved question is unchanged: this contributor is not an author of record and no affiliation was supplied. | **REWRITE** — not in the author list of record |
| `N-39` | Statements (Funding, Competing interests) | *(Unchanged from the submitted manuscript.)* | PLACEHOLDER WORDING ONLY - no declaration content is changed. The placeholder said the statement carried over unchanged from an earlier document, which is revision bookkeeping. It still says what it … | **REWRITE** — *(To be supplied by the authors.)* |
| `N-54` | Discussion (Limitation 13) | 13. **Six of nine original promoter sequences were not archived** by the original run and were re-fetched; the serving Ensembl release is unrecoverable. | Scientific Reports folds Limitations into the Discussion, so this overlay carries its own copy of the list. Kept word-for-word identical to canonical Limitation 13 after N-50. | **REWRITE** — 13. **Six of nine promoter sequences were not archived** by the run that first produced them and were re-fetched; the serving Ensembl release is unrecoverable. |

### 3.4 PLOS ONE overlay — 11 edits

| Edit | Section | Passage as it stood | Problem and required action | Final disposition |
|---|---|---|---|---|
| `N-26` | Discussion (opening) | **What the original analysis established.** Its central negative result is correct and survives every reanalysis we applied: under the published criterion no gene reaches FDR significance, before or … | Every variant opened its Discussion by appraising an earlier analysis rather than interpreting the study's own findings. The three scientific points are retained and stated as findings of this study. | **REWRITE** — **The negative result is robust.** Under the published criterion no gene reaches FDR significance — before or after identifier harmonisation, with or without t… |
| `N-27` | Discussion (cell composition) | We cannot distinguish altered transcription within a cell type from an altered mixture of cell types, and neither could the original analysis. | The clause compared this study's limitation with an earlier version's. | **REWRITE** — We cannot distinguish altered transcription within a cell type from an altered mixture of cell types. |
| `N-28` | Discussion (identifier finding) | **What did not survive.** Three things. Harmonising identifiers changed the candidate list, and two of the originally top-ranked genes proved to be identifier artefacts rather than biology | "What did not survive" organised the Discussion around what an earlier analysis got wrong. | **REWRITE** — **Where the apparent signal comes from.** Three findings bear on this. Harmonising identifiers changes the candidate list, and two genes that rank highly befor… |
| `N-32` | Statements (code availability) | The original analysis pipeline is publicly available at https://github.com/usamamanzoor1121-pixel/t2d-blood-lncrna under the MIT licence, orchestrated with Nextflow (`main.nf`) with pinned dependency… | Same framing as N-31 in the other two variants. | **REWRITE** — A public repository (https://github.com/usamamanzoor1121-pixel/t2d-blood-lncrna, MIT licence) holds the Nextflow-orchestrated reference-preparation and cohort-… |
| `N-35` | Statements (author-action note) | The revision code and derived outputs are > presently held on a local version-controlled branch that has not been pushed > to the public repository, and no DOI has been minted for them | Same framing in the PLOS ONE note. | **REWRITE** — The analysis code and derived outputs for this > study are not yet in the public repository, and no DOI has been minted for > them |
| `N-36` | Statements (author-action note) | A Zenodo deposit of the > revision branch would satisfy the DOI requirement. | Referred to the holdings as a revision branch. | **REWRITE** — A Zenodo deposit of the analysis code and > outputs would satisfy the DOI requirement. |
| `N-39` | Statements (Funding, Competing interests) | *(Unchanged from the submitted manuscript.)* | PLACEHOLDER WORDING ONLY - no declaration content is changed. The placeholder said the statement carried over unchanged from an earlier document, which is revision bookkeeping. It still says what it … | **REWRITE** — *(To be supplied by the authors.)* |
| `N-40` | Statements (Funding) | *(Unchanged from the submitted manuscript. PLOS ONE requires a funding statement naming each funder and grant number, or an explicit statement that the research received no specific funding.)* | Same placeholder-wording change as N-39, retaining the journal requirement note. | **REWRITE** — *(To be supplied by the authors. PLOS ONE requires a funding statement naming each funder and grant number, or an explicit statement that the research received… |
| `N-41` | Statements (PLOS ONE) | not in the author list of the submitted manuscript / enrichment results and motif re-analyses | Same two fixes as N-37 and N-33; the PLOS ONE overlay wraps these lines differently, so the earlier whitespace-tolerant patterns did not match across the line break. | **REWRITE** — not in the author list of record / enrichment results and motif analyses |
| `N-45` | Conclusions | promoter-motif interpretation offered previously is not supported once an appropriate background is used. | 'offered previously' could be read as the authors' own earlier draft. It refers to the prior published meta-analysis, and now says so. The scientific claim is unchanged. | **REWRITE** — promoter-motif interpretation reported in the prior meta-analysis is not supported once an appropriate background is used. |
| `N-53` | Abstract | of within-cohort signal. Two originally top-ranked candidates were identifier | Same alignment as N-52, in the PLOS ONE abstract. | **REWRITE** — of within-cohort signal. Two genes ranked highest before harmonisation were identifier |

## 4. Public scientific documentation

The repository's own scientific account carried the same framing, because it was
written from the manuscript. It was aligned in the same pass, so a reader moving
from the paper to the repository does not meet a different story.

**37 edits** across 14 files.

| Edit | File | Was | Now | Reason |
|---|---|---|---|---|
| `P-01` | `docs/research_questions.md` | ## What these questions are not **They were not preregistered.** The data had been analysed once before this work began, so no design writt… | ## Status of these questions **This study is not prospectively registered**, and no part of it should be described as such. Q1 and Q2 are c… | Matched the manuscript's own correction. The section recited the project's development chronology and sourced Q3 to a review of an earlier … |
| `P-02` | `docs/study_design.md` | ## Prespecification — stated precisely **This study was not preregistered, and nothing in it should be described as preregistered.** The da… | ## Specification status **This study is not prospectively registered**, and nothing in it should be described as such. Where advance specif… | Same correction as the manuscript's Methods preamble. Removed the development chronology and the sourcing of the main question to an intern… |
| `P-03` | `docs/interpretation_and_limitations.md` | \| prospectively preregistered \| **not preregistered**; stage designs were committed before each stage ran, which is weaker \| | \| prospectively registered \| **not registered**; the stability thresholds were, however, fixed before the analyses that use them \| | The contrast row cited the project's staged development as the weaker alternative to registration. It now contrasts registration with the o… |
| `P-04` | `docs/interpretation_and_limitations.md` | (see preserved baseline) | (aligned with the manuscript) | Mirrored the manuscript's superseded framing (appraising an earlier analysis rather than interpreting this study's findings). Aligned with … |
| `P-05` | `docs/interpretation_and_limitations.md` | (see preserved baseline) | (aligned with the manuscript) | Compared this study's limitation with an earlier version's; aligned with manuscript edit N-17. |
| `P-06` | `docs/interpretation_and_limitations.md` | (see preserved baseline) | (aligned with the manuscript) | Limitation 13 is a genuine scientific limitation and is retained; its wording referred twice to "the original" run. The fact is unchanged. |
| `P-07` | `README.md` | Readers should note that the documentation here describes the **completed** study: an earlier snapshot of this repository documented a firs… | The primary analysis is the **seven whole-blood cohorts, 456 samples**, with the PBMC series held out as a labelled sensitivity analysis; s… | A note explaining how this repository's own documentation had changed, and that earlier interpretations had not survived. That is developme… |
| `P-11` | `docs/results_summary.md` | The original promoter motif scan reproduced exactly - 90 of 90 rows, identical scores and positions. | A promoter motif scan applying no background model returns 90 motif-gene pairs, with identical scores and positions. | Public documentation aligned with the reconstructed manuscript: the analysis is described in its own terms, not as a reproduction of or inc… |
| `P-12` | `docs/results_summary.md` | Of the candidates named in the first-pass analysis, EPHA2, TPCN1, ... | Of the previously proposed candidate genes, EPHA2, TPCN1, ... | Public documentation aligned with the reconstructed manuscript: the analysis is described in its own terms, not as a reproduction of or inc… |
| `P-13` | `docs/results_summary.md` | Two of the originally top-ranked candidates were identifier artefacts | Two genes that rank among the highest before harmonisation are identifier artefacts (matches manuscript §3.6) | Public documentation aligned with the reconstructed manuscript: the analysis is described in its own terms, not as a reproduction of or inc… |
| `P-14` | `docs/statistical_methods.md` | The full analysis plus seven re-analyses, each omitting one cohort. | The full analysis plus seven further analyses, each omitting one cohort. | Public documentation aligned with the reconstructed manuscript: the analysis is described in its own terms, not as a reproduction of or inc… |
| `P-15` | `docs/analytical_workflow.md` | the full analysis plus seven leave-one-out re-analyses. | the full analysis plus seven leave-one-out analyses. | Public documentation aligned with the reconstructed manuscript: the analysis is described in its own terms, not as a reproduction of or inc… |
| `P-16` | `docs/analytical_workflow.md` | ## 11. Promoter motif re-analysis / Purpose. Re-examine a promoter motif interpretation | ## 11. Promoter motif analysis / Purpose. Test a promoter motif interpretation against an appropriate background | Public documentation aligned with the reconstructed manuscript: the analysis is described in its own terms, not as a reproduction of or inc… |
| `P-17` | `docs/results_summary.md` | (89 of 89 claims | (87 of 87 claims | Claim count corrected to the gate's actual total (87) after the two revision-comparison claims were retired. Not a relaxation: no data chan… |
| `P-18` | `README.md` | # -> 89 of 89 numerical claims | # -> 87 of 87 numerical claims | Claim count corrected to the gate's actual total (87) after the two revision-comparison claims were retired. Not a relaxation: no data chan… |
| `P-19` | `results/README.md` | # -> 89 of 89 numerical claims | # -> 87 of 87 numerical claims | Claim count corrected to the gate's actual total (87) after the two revision-comparison claims were retired. Not a relaxation: no data chan… |
| `P-20` | `scripts/README.md` | # 89 of 89 claims | # 87 of 87 claims | Claim count corrected to the gate's actual total (87) after the two revision-comparison claims were retired. Not a relaxation: no data chan… |
| `P-21` | `docs/analytical_workflow.md` | # 89 of 89 | # 87 of 87 | Claim count corrected to the gate's actual total (87) after the two revision-comparison claims were retired. Not a relaxation: no data chan… |
| `P-22` | `docs/reproducibility.md` | 89 of 89, in a clean isolated venv | 87 of 87, in a clean isolated venv | Claim count corrected to the gate's actual total (87) after the two revision-comparison claims were retired. Not a relaxation: no data chan… |
| `P-23` | `docs/reproducibility.md` | Expected: 89 of 89 numerical claims | Expected: 87 of 87 numerical claims | Claim count corrected to the gate's actual total (87) after the two revision-comparison claims were retired. Not a relaxation: no data chan… |
| `P-24` | `scripts/manuscript/build_journal_manuscripts.py` | this variant: 89 of 89 claims traced. | this variant: 87 of 87 claims traced. | Claim count corrected to the gate's actual total (87) after the two revision-comparison claims were retired. Not a relaxation: no data chan… |
| `P-25` | `scripts/manuscript/build_journal_manuscripts.py` | public release of the revision code | public release of the analysis code | Claim count corrected to the gate's actual total (87) after the two revision-comparison claims were retired. Not a relaxation: no data chan… |
| `P-26` | `docs/cohorts_and_samples.md` | scientific step, not a clerical one. Two genes ranked highly in the first-pass analysis proved to be identifier artefacts. | scientific step, not a clerical one. Two genes that rank among the highest before harmonisation are identifier artefacts. | Public documentation aligned with the reconstructed manuscript: the analysis is described in its own terms, not as a reproduction of or inc… |
| `P-27` | `docs/data_availability.md` | Six of nine original sequences were not archived by the first-pass run and were re-fetched; | Six of nine promoter sequences were not archived by the run that first produced them and were re-fetched; | Public documentation aligned with the reconstructed manuscript: the analysis is described in its own terms, not as a reproduction of or inc… |
| `P-28` | `docs/research_questions.md` | **This is the study's main contribution.** It was prompted by the internal pre-submission review and is answered by varying one factor at a… | **This is the study's main contribution.** It is answered by varying one factor at a time: | Public documentation aligned with the reconstructed manuscript: the analysis is described in its own terms, not as a reproduction of or inc… |
| `P-29` | `docs/reproducibility.md` | \| **`requirements.txt` covers only the original pipeline** \| Its own header says the pins are the dependencies "imported by 00-05_*.py". … | \| **`requirements.txt` covers only the `00-05_*.py` pipeline** \| Its own header says the pins are the dependencies "imported by 00-05_*.p… | Pipeline parts named by what they are (the 00-05_*.py / main.nf phase, the scripts/ steps, the R scripts) instead of by when they were writ… |
| `P-30` | `docs/reproducibility.md` | No `renv.lock`, no `sessionInfo()` capture, no R version statement. The revision's R scripts need Bioconductor | No `renv.lock`, no `sessionInfo()` capture, no R version statement. The R scripts under `scripts/` need Bioconductor | Pipeline parts named by what they are (the 00-05_*.py / main.nf phase, the scripts/ steps, the R scripts) instead of by when they were writ… |
| `P-31` | `docs/reproducibility.md` | \| **External tooling** \| Nextflow and a JDK ≥17 for the original pipeline orchestration \| | \| **External tooling** \| Nextflow and a JDK ≥17 for the `main.nf` pipeline orchestration \| | Pipeline parts named by what they are (the 00-05_*.py / main.nf phase, the scripts/ steps, the R scripts) instead of by when they were writ… |
| `P-32` | `docs/reproducibility.md` | The original pipeline's first phase is orchestrated by `main.nf` (Nextflow); the revision's steps are individual scripts under `scripts/`, … | The pipeline's first phase is orchestrated by `main.nf` (Nextflow); the remaining steps are individual scripts under `scripts/`, run in the… | Pipeline parts named by what they are (the 00-05_*.py / main.nf phase, the scripts/ steps, the R scripts) instead of by when they were writ… |
| `P-33` | `docs/software_environment.md` | The revision's Python steps additionally import: | The Python steps under `scripts/` additionally import: | Pipeline parts named by what they are (the 00-05_*.py / main.nf phase, the scripts/ steps, the R scripts) instead of by when they were writ… |
| `P-34` | `docs/software_environment.md` | Packages loaded by the revision's 14 R scripts, extracted from source: | Packages loaded by the 14 R scripts, extracted from source: | Pipeline parts named by what they are (the 00-05_*.py / main.nf phase, the scripts/ steps, the R scripts) instead of by when they were writ… |
| `P-35` | `docs/software_environment.md` | \| `requirements.txt` covers only the original pipeline \| the revision's Python deps are undocumented in the repo root \| draft manifest s… | \| `requirements.txt` covers only the `00-05_*.py` pipeline \| the Python dependencies of the `scripts/` steps are undocumented in the repo… | Pipeline parts named by what they are (the 00-05_*.py / main.nf phase, the scripts/ steps, the R scripts) instead of by when they were writ… |
| `P-36` | `README.md` | Two further gates check internal consistency and the rendered documents | Three further gates; the third is scan_historical_language.py, which asserts no manuscript or public document narrates its own editorial hi… | The removal is held in place by a standing gate rather than by one-time editing. |
| `P-37` | `README.md` | pinned Python dependencies for the original pipeline | pinned Python dependencies for the `00-05_*.py` pipeline | Pipeline parts named by what they are instead of by when they were written; the analysis named by its scope instead of as a revision. No fa… |
| `P-38` | `docs/results_summary.md` | are all evaluable in the revised whole-blood meta-analysis and **not significant** in it | are all evaluable in the whole-blood meta-analysis reported here and **not significant** in it | Pipeline parts named by what they are instead of by when they were written; the analysis named by its scope instead of as a revision. No fa… |
| `P-39` | `docs/software_environment.md` | that is, **the original pipeline only** | that is, **the `00-05_*.py` pipeline only** | Pipeline parts named by what they are instead of by when they were written; the analysis named by its scope instead of as a revision. No fa… |
| `P-40` | `docs/software_environment.md` | orchestrates the original pipeline (`main.nf`) | orchestrates the `main.nf` pipeline | Pipeline parts named by what they are instead of by when they were written; the analysis named by its scope instead of as a revision. No fa… |

## 5. Provenance records updated as a consequence

| Edit | Record | Why |
|---|---|---|
| `A-01` | `results/revised/stage10/stage10_figure_table_audit.tsv` | Table 5 is an inline table whose recorded source asset is docs/manuscript_revised.md, so its provenance hash tracks the whole manuscript file. The manuscript changed deliberately under this reconstruction, so the hash is refreshed rather than the guard weakened; the guard still fails on any unrecorded change. |

## 6. Deliberate RETAIN decisions

Not every match was a defect. These were read and kept.

| Passage | Why it stays |
|---|---|
| "approval and participant consent were obtained by the original studies" | Standard ethics wording. "Original studies" means the source GEO cohorts, not an earlier draft. |
| "a secondary analysis of primary expression data"; "reanalysis" for the study as a whole | Accurate description of the study type. The study *is* a reanalysis of public cohorts — that is its design, not its history. |
| "exploratory", "post hoc", "confirmatory" | Required scientific transparency. The brief explicitly protects these. |
| "the stability criteria were fixed before the leave-one-cohort-out analyses were run" | A real methodological property of the work, now stated as fact rather than as a defence of a process. |
| "promoter sequences are committed so the motif step runs offline" | A data-availability fact about where inputs live, not a version-control chronology. |
| `results/revised/...` paths in figure and table sources | Committed output paths. The numerical gate reads seventeen of them at run time; they are file locations, not narrative. |
| `docs/README.md`'s index of retained process files | Sits under a heading stating the files are not the study and should not be read as such. Describing them accurately is the opposite of concealment, so the section is scan-exempt by design. |

## 7. Standing enforcement

The audit is now a gate, not a one-time pass:
`scripts/manuscript/scan_historical_language.py`, run by
`tests/test_journal_variants.py`. It scans the four manuscripts and twelve
public scientific documents against 21 pattern families, reading whole documents
so a phrase split across wrapped lines is still caught.

Current result: **0 findings** in the manuscripts and **0** in the public
documentation. Machine-readable output: `historical_language_scan.json`.

