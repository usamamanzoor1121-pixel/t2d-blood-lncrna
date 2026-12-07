# Pre-release checklist — in dependency order

Derived from `../code_release_readiness.md`. Items 1–3 are author decisions;
4–7 are documentation; 8–9 need machine time. **Nothing here has been done**,
and nothing in this directory has been published.

## Author decisions — nothing else can proceed first

- [ ] **1. Decide to publish the revision code.** 113 of 124 code files are
      unpublished (CR-01). This is an authorship, licensing and timing
      decision, not a technical one, and it gates NARGAB entirely.
- [ ] **2. Choose the release vehicle.** Either push to the existing MIT
      repository, or deposit a snapshot with a DOI (Zenodo) and cite that.
      PLOS ONE's data policy and NARGAB's FAIR requirement are both satisfied
      by a DOI-bearing archive; only NARGAB additionally requires the code to
      be open source, which the MIT licence already satisfies.
- [ ] **3. Decide on the reference caches.** 11 already-public
      corresponding-author e-mail addresses sit in 10 tracked
      `europepmc_*.json` files (CR-05). Either strip the e-mail fields or
      release only the derived `reference_audit.tsv`.

## Documentation that must exist before release

- [ ] **4. Pin the revision's Python dependencies.** Draft in
      `requirements-revision.txt`; versions must be read from the real
      environment.
- [ ] **5. Record the R environment.** See `R_DEPENDENCIES.md`. Two hard
      blockers: Hobotnica has no recorded commit or tag, and no R version is
      stated anywhere.
- [ ] **6. State the Python version as a prerequisite.** The existing pins
      fail outright on Python ≥3.13, reproduced in this audit (CR-08). Add a
      `.python-version` or an explicit README prerequisite.
- [ ] **7. Rewrite the public README's reproduction section** to describe the
      two-phase workflow. Draft in `PROPOSED_RELEASE_README.md`.
- [ ] **7b. Apply the one path hard-code fix.** See `path_hardcode_fix.md`.

## Verification that needs a clean machine

- [ ] **8. Run the pipeline end to end once, from clean.** CR-12 is NOT
      VERIFIED and could not be verified here: it needs R + Hobotnica +
      Nextflow + JDK ≥17 + roughly 550 MB of GEO downloads, and the
      documented WSL reference environment became unavailable during this
      audit (`Wsl/Service/CreateInstance/HCS_E_CONNECTION_TIMEOUT`).
- [ ] **9. Confirm the 17 gate inputs regenerate.** Level 3 of the
      reproducibility ladder is untested. The gate currently *reads* those
      files; whether a fresh run reproduces them is unknown.

## Already satisfied — no action needed

- [x] No credentials, tokens or private keys anywhere (CR-03, six patterns
      scanned across every code, config, JSON, Markdown and text file).
- [x] All result-affecting randomness is seeded (CR-06, verified by reading
      the source after the scan's own regex gave two false positives).
- [x] Inputs are public with recorded accessions (CR-09).
- [x] All 17 verification inputs are committed and tracked (CR-10).
- [x] Final manuscript numbers reproduce in a clean environment, with newer
      libraries than the pins (CR-11: 89/89 across four documents).
- [x] No restricted or licensed material would be redistributed (CR-13).
