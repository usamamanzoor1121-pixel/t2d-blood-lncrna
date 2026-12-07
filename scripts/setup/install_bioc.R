# Stage 2 environment setup: install the three Bioconductor DE packages the
# Medvedeva review (Issue 2) requires, alongside the existing Welch's t-test.
#
# Run from WSL:  Rscript scripts/setup/install_bioc.R
#
# CRAN dependencies are pulled as precompiled Linux binaries from Posit Public
# Package Manager (Ubuntu 22.04 "jammy") to avoid a long from-source build of
# Rcpp/RcppArmadillo/ggplot2/etc.; Bioconductor packages themselves come from
# the Bioconductor repo for this R version (3.14 for R 4.1.2) and may compile
# from source. Nothing here is installed system-wide: everything lands in the
# user library, so no sudo/apt is required.

options(
  repos = c(CRAN = "https://packagemanager.posit.co/cran/__linux__/jammy/latest"),
  Ncpus = 6L
)

user_lib <- Sys.getenv("R_LIBS_USER", unset = .libPaths()[1])
dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
cat("Target library:", user_lib, "\n")
cat("R:", R.version.string, "\n")
cat("BiocManager version:", as.character(BiocManager::version()), "\n")

wanted <- c("DESeq2", "edgeR", "limma", "statmod", "matrixStats")
missing <- wanted[!wanted %in% rownames(installed.packages())]

if (length(missing) == 0L) {
  cat("All required packages already installed.\n")
} else {
  cat("Installing:", paste(missing, collapse = ", "), "\n")
  BiocManager::install(missing, ask = FALSE, update = FALSE, Ncpus = 6L)
}

cat("\n--- post-install verification ---\n")
for (p in wanted) {
  ok <- requireNamespace(p, quietly = TRUE)
  ver <- if (ok) as.character(utils::packageVersion(p)) else "NOT INSTALLED"
  cat(sprintf("%-14s %s\n", p, ver))
}
