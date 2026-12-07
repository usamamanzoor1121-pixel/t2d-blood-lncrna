# Public-release safety audit

## Summary

**No safety or privacy blocker was found.** Two items need an author decision —
licence review, and whether to strip cached e-mail fields — and neither is a
disclosure risk of the usual kind.

## Credentials, tokens and keys

Scanned every code, config, JSON, Markdown and text file outside `venv/`, `.git/`
and `PROJECT_CLEANUP/` for private-key blocks, AWS access keys, GitHub tokens
(including the `ghp_*` form), Slack tokens, `api_key` / `secret` / `password`
assignments, and bearer headers.

**Result: zero hits.** Re-scanned across 178 Markdown and CFF files after the
documentation rewrite: **zero hits**.

> A GitHub Personal Access Token was supplied in this stage's task prompt. **It was
> not used, and it was not written to any file in this repository.** It should be
> treated as compromised and revoked, because it was transmitted in conversation.
> No network operation was performed with it, no remote was created, and nothing
> was pushed.

## Personal information

**No `C:\Users\<name>` path exists anywhere in the repository.**

Eleven distinct e-mail addresses appear in ten tracked files, all inside
`europepmc_*.json` reference caches. These are **corresponding-author addresses
already printed in the cited papers** and served by the public Europe PMC API. The
risk is low, but they serve no verification purpose, so stripping the e-mail fields
before any release is recommended. The bulk caches
(`stage8/external_evidence_cache`, 134 files; `stage9/tf_evidence_cache`, 24 files)
are **git-ignored and would not be released**.

No participant-level data of any kind is present. The source series are public,
de-identified human gene expression measurements; ethical approval and participant
consent were obtained by the original studies.

## Machine-specific paths

| Location | Path | Decision |
|---|---|---|
| `install_nextflow.sh`, `run_nextflow.sh`, `setup_env.sh`, and the former README | `/mnt/d/T2D_lncRNA_Standalone` | pre-existing in the already-public first-pass scripts. Now **documented** as a portability gap in `docs/software_environment.md` |
| `scripts/manuscript/build_journal_suitability_matrix.py` | `D:\T2D_lncRNA_Standalone` | one hard-coded root; minimal fix recorded at `../submission_readiness/release_candidate/path_hardcode_fix.md`, **not applied** |
| two historical audit reports | `D:\T2D_lncRNA_Standalone` | records; not rewritten |
| `docs/software_environment.md` | `/mnt/d/...` | **deliberate** — it documents the gap above |

## Restricted and third-party material

| Item | Status |
|---|---|
| Raw GEO data | public; **not redistributed**, fetched by accession |
| GENCODE, HGNC, HOCOMOCO, GO OBO | public; **not committed**, fetched |
| Promoter sequences | committed deliberately so the motif step reproduces offline |
| `.hobotnica_src/` (third-party R source) | **git-ignored, not redistributed** |
| xCell / xCell2 | third-party, not vendored |
| GTEx v8 | retrieval manifest committed; no bulk data |

**No restricted, licensed or non-redistributable dataset is present.**

## Licensing — NOT cleared

MIT (`LICENSE`), unchanged by this stage. **This audit did not review whether MIT is
the correct choice**, and that review needs author input on:

- third-party code the workflow depends on — **Hobotnica**, xCell, xCell2 — and
  their own licence terms;
- whether depending on them (rather than vendoring) affects the choice;
- licensing of the committed derived outputs, which are data rather than code;
- institutional requirements at three institutions;
- existing copyright in the first-pass code.

**Recorded as unresolved.** No licence was changed, added or removed.

## Internal documents and the public narrative

Retained, and labelled internal in `docs/README.md` and `results/README.md`: all
`docs/stage*` reports and designs, `docs/decision_reports/`, `docs/review/` (the
pre-submission review), `docs/stage10_response_to_reviewer.md`, and the
`results/revised/stage11-15`, `manuscript_reconstruction`,
`submission_readiness` and `github_reconstruction` directories — 445 files.

These hold author decisions, internal audit findings and revision correspondence.
Nothing in them is confidential or personal, so they are **not** a disclosure risk;
they are process records, and the public scientific narrative no longer depends on
them.

If the authors would rather they were absent from a public release entirely, that
is a `.gitignore` entry or a separate archive branch. **It is an author decision
and was not taken here**, because the brief requires preserving the audit trail and
forbids rewriting history.

## Temporary files

No temporary file is tracked. Untracked and **left untouched**:

- `PROJECT_CLEANUP/` — pre-existing, not produced by this project's build, not
  inventoried, and no claim is made about its contents;
- `~$nuscript-FINAL (2).docx` — stale Word lock file, 162 bytes, dated
  26 November 2026, with no `WINWORD` process running. The file it locks is
  verified byte-identical to its Stage-0 hash. The user may delete it.

## Verdict

| Dimension | Status |
|---|---|
| credentials / tokens | **PASS** — none present |
| personal information | **PASS** — none beyond already-public author e-mails in caches |
| restricted data | **PASS** — none |
| third-party redistribution | **PASS** — none vendored |
| machine-specific paths | **PARTIAL** — documented; one minimal fix recorded, not applied |
| licensing | **NOT VERIFIED** — author decision required |
| internal documents | **PASS** — retained and labelled; exclusion is an author choice |
