# Stage 4 environment setup: cell-composition deconvolution.
#
# The review's preference order (Phase 2.1) is:
#   tier 1  custom CIBERSORTx matrix from a single-cell whole-blood atlas
#           (>=3 cells per type, incl. neutrophils) -- BLOCKED: CIBERSORTx needs a
#           personal account/licence token this session cannot create, and no
#           Docker is installed. See docs/decision_reports/cibersortx_access.md.
#   tier 2  xCell 2.0 with a custom reference
#   tier 3  LM22 + a neutrophil surrogate score (FCGR3B/CXCR2/CSF3R), flagged
#           approximate
#
# This installs xCell (v1), whose own 64-signature panel DOES include
# neutrophils -- the specific deficiency the review objects to in LM22 -- plus
# GSVA, which xCell requires. xCell2 targets a much newer R/Bioconductor than the
# 4.1.2 / Bioc 3.14 available here; whether it installs at all is checked and
# recorded rather than assumed.

options(
  repos = c(CRAN = "https://packagemanager.posit.co/cran/__linux__/jammy/latest"),
  Ncpus = 6L
)

cat("R:", R.version.string, "| Bioc:", as.character(BiocManager::version()), "\n")

# --- GSVA (Bioconductor), required by xCell ---------------------------------
if (!requireNamespace("GSVA", quietly = TRUE)) {
  cat("installing GSVA ...\n")
  BiocManager::install("GSVA", ask = FALSE, update = FALSE, Ncpus = 6L)
}

# --- xCell (GitHub; not on CRAN/Bioconductor) -------------------------------
if (!requireNamespace("xCell", quietly = TRUE)) {
  cat("installing xCell from GitHub (dviraran/xCell) ...\n")
  try(remotes::install_github("dviraran/xCell", upgrade = "never", quiet = FALSE),
      silent = FALSE)
}

# --- xCell2: attempt, but do not fail the script if the R version is too old --
if (!requireNamespace("xCell2", quietly = TRUE)) {
  cat("\nattempting xCell2 (the review's tier-2 preference) ...\n")
  res <- try(remotes::install_github("AlmogAngel/xCell2", upgrade = "never"),
             silent = TRUE)
  if (inherits(res, "try-error")) {
    cat("xCell2 install FAILED - recording the reason rather than silently",
        "falling back:\n")
    cat(as.character(res), "\n")
  }
}

cat("\n--- post-install verification ---\n")
for (p in c("GSVA", "xCell", "xCell2", "pracma", "quadprog", "preprocessCore")) {
  ok <- requireNamespace(p, quietly = TRUE)
  cat(sprintf("%-16s %s\n", p, if (ok) as.character(utils::packageVersion(p)) else "NOT INSTALLED"))
}

if (requireNamespace("xCell", quietly = TRUE)) {
  n_sig <- length(xCell::xCell.data$signatures)
  types <- unique(sub("%.*$", "", names(xCell::xCell.data$signatures)))
  cat("\nxCell signatures:", n_sig, "across", length(types), "cell types\n")
  neut <- grep("neutro", types, ignore.case = TRUE, value = TRUE)
  cat("neutrophil-related cell types present:",
      if (length(neut)) paste(neut, collapse = ", ") else "NONE", "\n")
}
