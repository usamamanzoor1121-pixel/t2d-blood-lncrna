# Stage 4 setup, second attempt. The first attempt failed two ways, both
# diagnosed rather than worked around blindly:
#
#  1. GSVA failed because CRAN's `rsvd` was unavailable from the configured
#     binary repo, which cascaded: rsvd -> BiocSingular -> GSVA. Fixed by
#     installing rsvd explicitly (falling back to CRAN source if the binary repo
#     has no build for this R version) before retrying GSVA.
#
#  2. xCell/xCell2 failed with "HTTP error 401 Bad credentials" because
#     remotes::install_github() picked up a stale GitHub PAT from this machine's
#     git credential store and sent it as authentication for a PUBLIC repo.
#     Fixed by bypassing the GitHub API entirely: the repo tarball is fetched
#     with curl (no auth needed for a public archive) and installed from the
#     local file.

options(Ncpus = 6L)
BIN <- "https://packagemanager.posit.co/cran/__linux__/jammy/latest"
SRC <- "https://cloud.r-project.org"

install_with_fallback <- function(pkgs) {
  for (p in pkgs) {
    if (requireNamespace(p, quietly = TRUE)) {
      cat(sprintf("  %-16s already present (%s)\n", p, utils::packageVersion(p)))
      next
    }
    cat("  installing", p, "from binary repo ...\n")
    try(utils::install.packages(p, repos = c(CRAN = BIN)), silent = TRUE)
    if (!requireNamespace(p, quietly = TRUE)) {
      cat("  binary repo failed for", p, "- retrying from CRAN source ...\n")
      try(utils::install.packages(p, repos = c(CRAN = SRC), type = "source"),
          silent = TRUE)
    }
    cat(sprintf("  %-16s %s\n", p,
                if (requireNamespace(p, quietly = TRUE))
                  as.character(utils::packageVersion(p)) else "STILL MISSING"))
  }
}

cat("--- step 1: the dependency that cascaded ---\n")
install_with_fallback(c("rsvd", "irlba"))

cat("\n--- step 2: BiocSingular, then GSVA ---\n")
options(repos = c(CRAN = BIN))
for (p in c("BiocSingular", "GSVA")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    cat("  installing", p, "...\n")
    try(BiocManager::install(p, ask = FALSE, update = FALSE, Ncpus = 6L), silent = TRUE)
  }
  cat(sprintf("  %-16s %s\n", p,
              if (requireNamespace(p, quietly = TRUE))
                as.character(utils::packageVersion(p)) else "STILL MISSING"))
}

cat("\n--- step 3: xCell from a directly-downloaded tarball (no GitHub API) ---\n")
if (!requireNamespace("xCell", quietly = TRUE)) {
  tb <- file.path(tempdir(), "xCell.tar.gz")
  url <- "https://codeload.github.com/dviraran/xCell/tar.gz/refs/heads/master"
  rc <- system2("curl", c("-sSL", "--max-time", "180", "-o", shQuote(tb), shQuote(url)))
  cat("  curl exit:", rc, "| size:",
      if (file.exists(tb)) file.info(tb)$size else NA, "bytes\n")
  if (file.exists(tb) && file.info(tb)$size > 100000) {
    try(utils::install.packages(tb, repos = NULL, type = "source"), silent = FALSE)
  } else {
    cat("  download did not produce a plausible tarball; not attempting install\n")
  }
}

cat("\n--- post-install verification ---\n")
for (p in c("rsvd", "irlba", "BiocSingular", "GSVA", "xCell",
            "pracma", "quadprog", "preprocessCore")) {
  ok <- requireNamespace(p, quietly = TRUE)
  cat(sprintf("%-16s %s\n", p, if (ok) as.character(utils::packageVersion(p)) else "NOT INSTALLED"))
}

if (requireNamespace("xCell", quietly = TRUE)) {
  sigs <- xCell::xCell.data$signatures
  types <- unique(sub("%.*$", "", names(sigs)))
  cat("\nxCell loaded:", length(sigs), "signatures across", length(types), "cell types\n")
  neut <- grep("neutro|granulo", types, ignore.case = TRUE, value = TRUE)
  cat("granulocyte/neutrophil cell types present:",
      if (length(neut)) paste(neut, collapse = ", ") else "NONE", "\n")
}
