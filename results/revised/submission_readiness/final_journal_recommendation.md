# Final journal recommendation — after the submission-readiness audit

This supersedes the ranking in
`results/revised/manuscript_reconstruction/journal_selection/final_journal_recommendation.md`
on one point, for one reason: **NARGAB's code-release condition is not met, and
meeting it is an author decision that has not been taken.**

**Recommendation: submit to Scientific Reports first.** NARGAB remains the
better scientific fit and should be the target *if and when* the code is
released — but it cannot be first while a condition of its publication is
unsatisfied.

---

## 1. Decision table

| | NAR Genomics and Bioinformatics | Scientific Reports | PLOS ONE |
|---|---|---|---|
| **Scientific fit** | **Best.** Scope explicitly admits "the computational re-analysis of public datasets" and states "Reproducibility is a strong focus"; real precedent for FDR-behaviour benchmarking (`lqaf117` 2025, `lqag128` 2026, `lqaa093`) | **Good.** Broad remit; publishes technically sound work "irrespective of perceived impact" — the property a null result most needs | **Good.** The only candidate that states outright "we consider negative and null results"; impact and novelty are not criteria |
| **Article-type eligibility** | **PASS** — Standard Paper, now verified. No word or abstract limit published | **PASS** — single Article type, all limits met and verified (17-word title, 194-word abstract, 4,248-word main text) | **PASS** — Research Article; all limits met (186-char title, 297-word abstract) |
| **Code / data compliance** | **FAIL — blocking.** Release of all code is "a condition of publication". 113 of 124 code files unpublished; R environment and Hobotnica provenance undocumented; pinned env fails to install on current Python | **PARTIAL.** Data availability mandatory and satisfiable now (GEO accessions). Code expected but not a stated condition of publication | **PARTIAL.** Deposition expected at submission with a DOI or accession; GEO accessions cover the primary data, derived outputs have no DOI |
| **Manuscript compliance** | **PARTIAL** — Acknowledgements placeholder; reference style not NAR; supplementary not a single PDF; 300 dpi unverified; AI disclosure in the wrong section | **PARTIAL** — structure and all limits verified PASS; AI disclosure in the wrong section; figure specs unverified; 19 pages against an "ideally ≤11" guidance | **PARTIAL** — structure verified PASS; AI disclosure in the wrong section; **figure format may not comply** (ours are PNG); SI captions not in PLOS form; CRediT required in the form |
| **Unresolved author decisions** | AD-02, AD-03 block; AD-07 gating; plus the release decision | AD-02, AD-03 block; AD-07 gating | AD-02 (incl. CRediT), AD-03 block; AD-07 gating |
| **APC uncertainty** | USD 3,625 list; **Pakistan 25% discount, applied automatically by corresponding-author address** → ≈ USD 2,719. Lost entirely if the UAE-based co-author is corresponding | **USD 1,790** + VAT list; **Pakistan on neither waiver nor discount list**; discretionary request must be filed **at submission**, form within **14 days** | USD 3,165; Global Equity does **not** cover PLOS ONE; PFA is discretionary and must be applied for **at submission**, never later |
| **Overall** | **First choice conditional on release.** Not submittable today | **Recommended first submission.** Fewest blockers, lowest cost, all verified limits met | **Credible alternative**, strongest for a null result; highest cost and the most figure-format risk |

## 2. Why the order changed

The previous stage ranked NARGAB first and said so conditionally — "the only
blocking item is public code/data release". This audit measured that item and
found it **larger than recorded**:

- not a branch to push but **113 of 124 code files**, spanning every figure
  and table in the manuscript;
- the public repository represents a **different, earlier workflow**;
- the R environment — Bioconductor, xCell, and **Hobotnica with no recorded
  commit or tag** — is documented nowhere;
- the pinned Python environment **fails to install** on a current interpreter.

None of that is irrecoverable, and `code_release_readiness.md` §4 explains why
it is achievable. But all of it is author work that has not started, and
NARGAB will not publish without it. Submitting there first means holding the
manuscript until that work is finished.

Scientific Reports asks for a data-availability statement that is **already
satisfiable** — the primary data are public GEO series with accessions in
Table 1 — and treats code availability as an expectation rather than a
condition of publication. Its limits are all met and verified. Its APC is
roughly USD 900 cheaper than NARGAB's even after NARGAB's automatic discount.

**This is not an elevation on metrics.** Scientific Reports' JIF (4.9) does
exceed NARGAB's (3.0), and that is explicitly **not** the reason: NARGAB
remains the better scientific home and would be first if the code were out.
The reason is one unmet condition of publication and one unstarted body of
author work.

## 3. If the code release does go ahead

Then **NARGAB returns to first place** and the order becomes NARGAB →
Scientific Reports → PLOS ONE. The release is the single highest-value action
available to the authors: it unblocks the best-fitting journal, satisfies PLOS
ONE's deposition expectation, and strengthens the Scientific Reports
submission at no cost.

`release_candidate/PRE_RELEASE_CHECKLIST.md` sequences the work. Items 1–3 are
decisions, 4–7 are documentation, 8–9 need a clean machine.

## 4. Before any submission, in order

1. **AD-02** — authorship. Blocks all three. Only the authors can answer.
2. **AD-03** — relocate and adapt the AI disclosure into Methods (C-03). The
   policy is now known for all three journals; only approval is needed.
3. **C-02** — make the code-availability statements true, or publish first.
4. **C-04** — build a submission-clean mode. Today no uploadable file can be
   produced without hand-editing a generated DOCX, because each manuscript
   carries deliberate `AUTHOR ACTION` / `AUTHOR QUERY` guard blocks.
5. **C-01** — restore the "moderate stability is not replication" statement to
   the Scientific Reports version. Five words; fits the cap.
6. **Funding and competing interests** — undrafted in all three. All three
   journals require positive statements. Author information; this audit may
   not supply it.
7. **Figure format** — verify dpi and accepted formats. The one item that
   could force figure regeneration, and it is unverified for every journal.
8. **File the APC waiver request with the submission.** At Scientific Reports
   and PLOS ONE the opportunity is **permanently lost** if not filed at
   submission.

## 5. Explicit non-claims

- **No acceptance probability is offered** for any journal.
- **No APC waiver is confirmed.** Everything in
  `APC_and_waiver_assessment.md` is published policy and apparent
  eligibility; nothing has been confirmed by a publisher, and no publisher was
  contacted.
- **No journal was elevated on Impact Factor.** The two highest-JIF journals
  assessed in the previous stage (Diabetologia 10.4, Diabetes 9.3) remain
  not-recommended on scope, and nothing here revisits that.
- **No additional journals were assessed and no further manuscripts were
  generated**, per the brief.
