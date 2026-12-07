# Final journal recommendation

**Status: an informed recommendation, not a decision.** AD-07 — the choice of
target journal — is the authors'. Every prior stage refused to resolve it; this
addendum supplies the evidence it was waiting for.

All metric values are the **2025 Journal Impact Factor**, from the **Journal
Citation Reports 2026 edition, released 17 June 2026** (Clarivate's 2026 release
reflects 2025 citation data). Where a value could not be obtained from an
official or authoritative source it is marked **unverified** and left blank —
never estimated. Full provenance per journal is in `journal_metrics.csv`; the
per-criterion assessment is in `journal_suitability_matrix.csv`.

---

## 1. What this manuscript actually is

Classified against the brief's categories, and deliberately not inflated:

| Category | Verdict |
|---|---|
| **A. Original diabetes research** | **No.** No new diabetes biology or pathophysiology. The disease is the subject matter, not the contribution. |
| **B. Medical genomics research** | **Partly.** Human-health genomics framing, but no clinical or diagnostic claim. |
| **C. Computational transcriptomics research** | **Yes.** This is the core. |
| **D. Methodological evaluation / benchmarking** | **Yes.** This is the most defensible novel component — the 1,000-replicate simulation benchmarking of replication criteria, and the measurement of how conclusions move under cohort, method, cell-composition and identifier choices. |
| **E. A combination** | **Yes — C + D, with a secondary B. Explicitly not A.** |

Three properties drive every judgement below: **the primary result is null**,
**the work is purely computational with no new data**, and **the contribution is
an evaluation rather than a discovery**.

This classification is the reason the two highest-metric journals assessed are
*not recommended*. It would be easy to reclassify this paper as category A and
chase a JIF of 10.4; it would also be false.

## 2. Primary target and two sequential alternatives

### Primary: NAR Genomics and Bioinformatics — 2025 JIF 3.0, 5-year 4.9, CiteScore 4.1

The only candidate whose **own scope statement names this exact study design as
acceptable**:

> "Biological results may be supported by novel experimental or by **the
> computational re-analysis of public datasets**."
> "**Reproducibility is a strong focus of the journal.**"

It also has real, verified precedent for the paper's most novel component —
false-discovery-behaviour evaluation and benchmarking with simulation:

- *Comprehensive benchmark of differential transcript usage analysis for bulk and
  single-cell RNA sequencing*, NAR Genom Bioinform 7(3):lqaf117 (2025)
- *CellDEEP highlights issues in differential gene expression in scRNA-seq*,
  8(4):lqag128 (2026) — a paper whose contribution is itself a critique of DE practice
- *dearseq: a variance component score test … that effectively controls the false
  discovery rate*, 2(4):lqaa093

Novelty is satisfiable without overstatement: the journal accepts "novel methods,
novel biological findings **or a combination of both**", so an evaluation
contribution is not disqualified.

**The blocking condition.** NARGAB requires authors to "publicly release all data
and software code underlying any published paper **as a condition of
publication**", with FAIR data and software and a strict open-source policy.
**The current state does not satisfy this, and the gap is specific.** A public
MIT-licensed repository already exists for the **original** analysis
(`github.com/usamamanzoor1121-pixel/t2d-blood-lncrna`, Nextflow-orchestrated,
pinned dependencies). What is not public is **this revision**: every revised
per-cohort differential-expression result, meta-analysis table, deconvolution
output, stability and signature assessment, enrichment and motif re-analysis,
figure and supplementary table sits on a local branch of a working repository
that has no git remote configured and has never been pushed. Releasing it is an
outstanding author decision, and at NARGAB it is a condition of publication
rather than a courtesy.

### First alternative: Scientific Reports — 2025 JIF 4.9, 5-year 4.8, CiteScore 6.9

The best combination of realistic acceptance, higher visibility than the primary
target, and the one editorial property a null result most needs: it publishes
technically sound original research **irrespective of perceived impact**.

Verified precedent for the exact data type, all 2025, all GEO reanalyses of T2D
transcriptomes including lncRNAs — *Sci Rep* **15**:37288, **15**:16931,
**15**:44904. The caveat matters and is stated rather than buried: every one of
those is a positive-finding biomarker paper. There is no in-house precedent for
our framing, so the Abstract must establish in its first two sentences that the
contribution is the sensitivity measurement, not the absence of a signature.

It is also the **cheapest** of the three (see §5).

### Second alternative: PLOS ONE — no JIF published by PLOS, by policy

The most robust destination for a sound null, and the only candidate that says so
outright:

> "In keeping with our mission to publish all valid research, **we consider
> negative and null results.**"

Impact and novelty are **not** among its seven publication criteria. The one
condition to meet is the replication clause: work that replicates or closely
resembles prior work needs "a sound scientific rationale" and must discuss the
existing literature. The manuscript already does this — the delta against the
eight-cohort meta-analysis is the paper's stated contribution — but it must be
explicit in the cover letter.

Use this if both NARGAB and Scientific Reports decline. The trade-off is
visibility and the absence of a quotable JIF.

## 3. The rest of the shortlist, and why they are not the primary target

**Most ambitious worth attempting — Genomics, Proteomics & Bioinformatics
(2025 JIF 7.2, CiteScore 13.9).** Subject matter fits: omics large-scale data
acquisition, analysis and curation. But the journal describes itself as
publishing "high-quality discoveries" and "high-impact research contributions",
and an evaluation reporting no new biology is a poor match for "discoveries". Its
article types could not be verified — the General Instructions URL returns HTTP
404 — so eligibility is genuinely unknown. Worth one attempt only if the authors
accept a probable fast desk rejection, and only after asking the editorial office
whether the article type exists.

**Best diabetes-facing option — Endocrinology, Diabetes & Metabolism
(2025 JIF 3.4, CiteScore 5.1, 35% acceptance, 20-day median first decision).**
Its stated scope explicitly includes **meta-analyses**, which is the closest
article-type match for a cross-cohort synthesis anywhere in the diabetes family.
Shortlisted because it is the only realistic way to reach a diabetes readership.
The risk is being judged insufficiently clinically actionable. Choose it over the
genomics route only if reaching clinicians matters more than fit.

**Not shortlisted: BMC Medical Genomics (2.6) and BMC Genomics (3.9).** Both
carry the clause the brief asked me to reassess, and the reassessment is in §4.

**Not shortlisted: Frontiers in Genetics.** Viable, but offers no advantage over
Scientific Reports on breadth or NARGAB on fit — and its Impact Factor and
CiteScore are displayed on its own pages **with no year label at all** (and
`/impact` returns 404), so the authors could not currently state a JCR-dated
figure for it.

**Not shortlisted: Bioinformatics Advances (2.6).** Scope does admit "biological
contributions for which the application of advanced computational methods is an
essential factor", so no new algorithm is strictly needed. But an Original
Article must be "a substantial novel contribution" presenting "novel biomedical
insights", which is hard to claim honestly for a null. Send the presubmission
enquiry the journal itself recommends before investing in an adaptation. Caps of
50 references and 6 tables would also require real trimming.

## 4. Reassessment of the BMC pooled-analysis restriction, as requested

The restriction is real and identical in both journals:

> "Non-commissioned pooled analyses of selected published research and
> bibliometric analyses will not be considered."

**Is this study a pooled analysis of selected published research? No — and the
distinction is substantive, not a workaround.** The study obtains **primary
measurement data** (gene-expression matrices) from eight public GEO series and
re-derives every per-cohort statistic itself. No published effect estimate,
result or conclusion is pooled anywhere in the manuscript. The cohorts were
included by data availability against stated criteria, not selected from the
literature for their findings. That is a reanalysis of primary data, closer to an
individual-participant-data analysis than to a literature meta-analysis.

**But that is not the reason to avoid these journals. The article-type definition
is:**

> "Research articles should report on **original primary research**, or present a
> **new experimental or computational method, test or procedure**."

Neither limb fits cleanly. The study is **not original primary research** — no
new data were generated — and it presents **no new method**. Our contribution is
the rigorous application of established methods (DESeq2, limma, Stouffer
synthesis, xCell, HOCOMOCO scanning) plus a simulation benchmark. Calling that "a
new computational test or procedure" would be exactly the manufactured novelty
the brief forbids.

**Verdict: eligible on the pooled-analysis clause, but genuinely at risk of a
desk rejection on article type, at the editor's discretion.** This is a material
downgrade. The Stage 14 assessment called BMC Medical Genomics the **best
scientific fit** and ranked it first; it did so without having read this clause,
having been unable to access author instructions at the time. On the evidence now
available, both BMC journals are **plausible, not strong**, and NARGAB offers the
same subject fit with an *explicit* welcome for public-data reanalysis instead of
an ambiguous one. The earlier ranking is superseded.

## 5. Publication costs and open-access requirements

| Journal | Article processing charge | Note |
|---|---|---|
| Scientific Reports | £1,290 / **USD 1,790** / €1,490 + VAT | Cheapest of the three by a wide margin |
| PLOS ONE | **USD 3,165** | Institutional partnerships can reduce or eliminate |
| NAR Genomics and Bioinformatics | **USD 3,625**, mandatory (fully open access) | OUP Read-and-Publish agreements may discount or cover it |

**This may be the single most actionable practical finding.** All three are
open-access, so an APC is unavoidable for each. Two of the three authors are at
Pakistan-based institutions, and **OUP states that corresponding authors in low-
and middle-income countries and regions may receive a discount or waiver of the
APC**; PLOS and Springer Nature operate comparable schemes. Pakistan's specific
eligibility under each scheme was **not verified here** and should be checked
before the choice is finalised — it could invert the cost ranking entirely, and
it bears on which author is listed as corresponding.

## 6. Journals assessed and not recommended, with the reason

| Journal | 2025 JIF | Why not |
|---|---:|---|
| **Diabetologia** | 10.4 | Requires work that "represent[s] an important advance in knowledge" in diabetes, and operates rapid triage with no presubmission enquiries. This study offers a warning about study design, not an advance in diabetes knowledge. Original Articles are also capped at 4,000 words of main text (excluding the abstract) against the manuscript's measured 6,219 — a 36% cut. |
| **Diabetes** | 9.3 | Scope is the physiology and pathophysiology of diabetes — pathogenesis, islet function, intermediary metabolism, pharmacological mechanisms. The manuscript addresses none of them. 12.39% acceptance. The mismatch is categorical, not a matter of framing. |
| **Bioinformatics** | 5.5 | Original Papers require "models, algorithms, software involving new methods, biological databases and network information services". This manuscript introduces no new algorithm, software or database, and per the brief's own instruction routine use of established methods must not be presented as a new one. No eligible framing exists. |
| **Diabetes Research and Clinical Practice** | unverified | Written for "health-care providers and clinically oriented researchers". This study changes nothing in patient care. Metrics also could not be verified: two retrievals gave conflicting unlabelled values (JIF 7.4 and 8.180), and the three-decimal form is not Clarivate's current format, indicating an aggregator rather than an official source. |
| **Biology Methods & Protocols** | 2.4 | A Methods Article requires a new or improved biological method with validation. There is none. **Dropped from the earlier three-journal shortlist**: recommending it would require manufacturing a method contribution. |
| **PLOS Computational Biology** | none published | Requires "works of exceptional significance", originality and innovation, and significant biological and/or methodological insight. A single-disease null sensitivity analysis does not meet that bar. Separately, the "complementary research" route built for extending recent findings requires submission **within six months of the original publication**; the eight-cohort meta-analysis this work extends appeared in late 2025 (*Int J Mol Sci* 2025;26(24):12046), so that window has closed. |

Note that the two highest Impact Factors assessed, 10.4 and 9.3, are both in this
table. **Impact Factor has not been allowed to override scientific suitability.**

## 7. Recommended sequence

1. **Resolve public code and data release first.** It is a condition of
   publication at NARGAB and effectively at PLOS ONE, and it is currently unmet:
   no remote exists and the revision branch is unpushed. This gates the primary
   target, so it is the first action, not a submission-time detail.
2. **Check LMIC APC waiver eligibility** for the corresponding author's
   institution at all three shortlisted journals (§5).
3. **Submit to NAR Genomics and Bioinformatics.**
4. If declined, **Scientific Reports** — the adaptation is modest and the APC is
   lower.
5. If declined, **PLOS ONE.**
6. Consider **Endocrinology, Diabetes & Metabolism** instead of step 3 only if a
   diabetes readership is the priority, and **Genomics, Proteomics &
   Bioinformatics** only as a deliberate long shot with a prior scope enquiry.

## 8. Author decisions this bears on

Selecting a journal resolves **AD-07** and in turn unblocks:

- **AD-03** — the AI-use disclosure wording, which the authors chose to take in
  the journal's required form.
- **AD-02** — the CRediT half of the authorship and contributions statement,
  which requires the journal's taxonomy.
- Reference style, word limits, abstract structure and figure specifications,
  all of which remain journal-neutral in the current manuscript.

**AD-08/BRS and AD-11 are unaffected by journal choice** and still need author
input on their own merits.

## 9. What was not verified

Stated so it is visible rather than implied:

- **Quartiles.** Clarivate's JCR is paywalled. Only NARGAB publishes a category
  rank on its own page (22/67 in Mathematical & Computational Biology, from which
  Q2 is arithmetic, flagged as derived). Diabetologia's page claims a top-quartile
  position but ties it explicitly to the **2023** Impact Factors, so it is not a
  current quartile and is not treated as one.
- **CiteScore** for Diabetologia, Diabetes, BMC Genomics and BMC Medical
  Genomics; **5-year JIF** for the OUP titles and for Endocrinology, Diabetes &
  Metabolism. Not shown on their own pages.
- **Frontiers in Genetics' metric year** — absent from its own pages entirely.
- **Genomics, Proteomics & Bioinformatics' article types and data policies** —
  the instructions URL returns HTTP 404.
- **Acceptance rates**, except where a journal published its own (Diabetes
  12.39%; Endocrinology, Diabetes & Metabolism 35%).
- **Whether any specific submission would be accepted.** Precedent shows a
  journal has published comparable work; it is not evidence that a new comparable
  submission would succeed.
