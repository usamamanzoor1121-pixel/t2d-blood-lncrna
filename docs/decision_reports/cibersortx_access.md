# Decision report: CIBERSORTx access for whole-blood deconvolution (Issue 3)

Date: 2026-11-11.

## The unresolved question

Dr. Medvedeva's review names CIBERSORTx (with a custom whole-blood single-cell
reference) as the *preferred* deconvolution approach for Issue 3, with xCell or
LM22+neutrophil-surrogate explicitly pre-authorized as a fallback. CIBERSORTx is
not a pip/CRAN/Bioconductor package — it is accessed either (a) via a web portal at
`cibersortx.stanford.edu` that requires account registration and per-job manual
submission, or (b) via a Docker image that requires a personal license token
obtained the same way. This session confirmed directly: the website itself is
reachable (HTTP 200), but no Docker is installed on this machine, and no
registration/token exists or can be created by this agent — it requires a real
person's name/email/institutional affiliation and acceptance of CIBERSORTx's own
academic-use license terms.

## Available options

1. **User registers a CIBERSORTx account** (free for academic use) and either
   (a) provides this session with a license token to script the Docker path once
   Docker is installed, or (b) runs the handful of required jobs manually through
   the web UI (upload the 8 cohorts' expression matrices + a chosen/custom
   single-cell reference, download the resulting fraction matrices) and hands the
   output CSVs back for this session to analyse. Fully satisfies the review's
   *preferred* approach.
2. **Use the pre-authorized fallback now**: xCell (CRAN/Bioconductor, confirmed
   reachable) run against the standard LM22 reference, plus a 3-gene
   (FCGR3B/CXCR2/CSF3R) neutrophil surrogate score computed directly from each
   cohort's own expression matrix, with every output explicitly labelled
   "approximate" per the review's own instruction. Requires no external account,
   no license token, and no manual step — can proceed immediately.
3. **Investigate `immunedeconv`** (a CRAN/Bioconductor meta-package wrapping
   multiple deconvolution methods including xCell and EPIC) as a single consistent
   interface for option 2, rather than calling xCell directly — a minor engineering
   convenience, not a different scientific choice.

## Recommendation

**Proceed with option 2 now** (xCell + LM22 + neutrophil surrogate, explicitly
labelled approximate) so Stage 4 is not blocked waiting on an external account that
only the user can create. If the user later registers for CIBERSORTx and provides
either a license token or manually-produced output files, this session will treat
that as a welcome upgrade — re-running the before/after composition-adjustment
comparison with the better reference — rather than a required blocker. The
manuscript's Methods section will state plainly which path was actually used and
why (per Part 8: "never silently substitute methods").

## What depends on this decision

Stage 4 (cell-composition analysis) and everything downstream of it that reports
composition-adjusted vs. unadjusted DE results (Issue 3's own before/after
comparison; parts of supplementary tables S4/S5).

## Action taken

Proceeding with option 2 as the working default for Stage 4. No CIBERSORTx claim
will appear anywhere in the revised manuscript or its methods documentation unless
this decision is revisited and a real CIBERSORTx run actually occurs.
