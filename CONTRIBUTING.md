# Contributing

Thank you for looking. This repository holds the analysis code and committed
outputs for a specific completed study, so the most valuable contributions are
corrections and reproduction reports rather than new features.

## The most useful things you can do

**Report a number that does not reproduce.** The fastest check needs only pandas,
numpy and scipy and downloads nothing:

```bash
python scripts/manuscript/validate_manuscript_numbers.py
```

It prints which claim failed and what it derived. A report of the form "claim X
expected Y, got Z", with your interpreter and library versions, is immediately
actionable.

**Report a reproduction failure.** Please say which of the five levels in
[`docs/reproducibility.md`](docs/reproducibility.md) you were attempting. Levels 2,
3 and 5 are already known to be unverified, and the specific blockers are listed
there — a report confirming or narrowing one of those is useful; a report that
"it doesn't run" without that detail is harder to act on.

**Point out a scientific overstatement.** The documentation deliberately
distinguishes, for example, genomic inflation from false-discovery control,
stability from replication, and untestable from tested-and-null. If you find a
place where that discipline slips, please say so — that is a bug.

## Scientific ground rules

Pull requests that change scientific content need to respect these, because the
study's conclusions depend on them:

- **Numbers are not edited by hand.** Every numerical claim must be re-derivable
  from a committed output. If a number changes, the output it derives from must
  change first, and the gate must still pass.
- **Pre-specified thresholds are not adjusted.** The stability-class definitions
  live in `docs/stage7_design.md` and are read at run time by the gate. Changing
  them after seeing results would invalidate the classification.
- **Tests are not weakened to make them pass.** If a check fails, either the code
  is wrong or the check is wrong; establish which before changing either, and say
  which in the pull request.
- **Hedges are load-bearing.** Qualifications such as "not independent
  replication", "enrichment scores, not measured fractions" and "limited by
  testability" are asserted by the test suite. Removing one will fail CI-equivalent
  checks, by design.
- **No new scientific claim without an output behind it.** The repository must not
  assert more than the manuscript and the committed outputs support.

## Practical notes

- **Please don't reorganise paths.** The verification gates read specific paths
  under `results/` and read thresholds from `docs/stage7_design.md`. Renaming for
  tidiness breaks verification for no scientific gain. See
  [`scripts/README.md`](scripts/README.md).
- **Historical directories are deliberate.** Some directories and test files are
  named after revision stages. They hold current, working code and several assert
  that earlier frozen outputs have not changed. Please don't consolidate them.
- **Internal records stay.** `docs/stage*`, `docs/decision_reports/`,
  `docs/review/` and the `results/revised/stage*`,
  `manuscript_reconstruction/`, `submission_readiness/` and
  `github_reconstruction/` directories are the project's audit trail. They are not
  part of the public scientific narrative — see [`docs/README.md`](docs/README.md) —
  but they are not clutter either.
- **Run the suites before opening a pull request.** See
  [`tests/README.md`](tests/README.md).

## Environment

The R environment and the Hobotnica package version are **not currently pinned** —
a known gap recorded in
[`docs/software_environment.md`](docs/software_environment.md). If you can
contribute a verified `renv.lock` or a `sessionInfo()` capture from a working
environment, that would close one of the repository's real reproducibility
blockers.

## Data

Please do not add raw GEO data to the repository. The series are public and are
fetched by accession; mirroring them would create a second, unversioned source of
truth. See [`docs/data_availability.md`](docs/data_availability.md).

## Licence

Code is MIT-licensed (see [`LICENSE`](LICENSE)). By contributing you agree your
contribution is released under the same terms.
