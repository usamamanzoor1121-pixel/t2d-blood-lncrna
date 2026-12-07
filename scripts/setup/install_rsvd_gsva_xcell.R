# rsvd 2.0.0 requires R >= 4.4.0; this environment has R 4.1.2, and CRAN serves
# only the newest source version. Install the era-appropriate archived version
# (rsvd 1.0.5, which declares R >= 4.0) so the dependency chain
# rsvd -> BiocSingular -> GSVA -> xCell can complete.
options(Ncpus = 6L, repos = c(CRAN = "https://cloud.r-project.org"))
cat("R:", R.version.string, "\n")
url <- "https://cran.r-project.org/src/contrib/Archive/rsvd/rsvd_1.0.5.tar.gz"
tb <- file.path(tempdir(), "rsvd_1.0.5.tar.gz")
rc <- system2("curl", c("-sSL", "--max-time", "120", "-o", shQuote(tb), shQuote(url)))
cat("curl exit:", rc, "size:", if (file.exists(tb)) file.info(tb)$size else NA, "\n")
if (!requireNamespace("rsvd", quietly = TRUE)) {
  install.packages(tb, repos = NULL, type = "source")
}
cat("rsvd:", if (requireNamespace("rsvd", quietly=TRUE)) as.character(packageVersion("rsvd")) else "FAILED", "\n")
for (p in c("BiocSingular", "GSVA")) {
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, ask=FALSE, update=FALSE, Ncpus=6L)
  cat(p, ":", if (requireNamespace(p, quietly=TRUE)) as.character(packageVersion(p)) else "FAILED", "\n")
}
if (requireNamespace("GSVA", quietly=TRUE) && !requireNamespace("xCell", quietly=TRUE)) {
  tb2 <- file.path(tempdir(), "xCell.tar.gz")
  system2("curl", c("-sSL","--max-time","180","-o",shQuote(tb2),
                    shQuote("https://codeload.github.com/dviraran/xCell/tar.gz/refs/heads/master")))
  install.packages(tb2, repos = NULL, type = "source")
}
cat("\n--- final ---\n")
for (p in c("rsvd","BiocSingular","GSVA","xCell")) {
  cat(sprintf("%-14s %s\n", p, if (requireNamespace(p, quietly=TRUE)) as.character(packageVersion(p)) else "NOT INSTALLED"))
}
if (requireNamespace("xCell", quietly=TRUE)) {
  types <- unique(sub("%.*$","",names(xCell::xCell.data$signatures)))
  cat("\nxCell cell types:", length(types), "\n")
  cat("granulocyte/neutrophil types:", paste(grep("neutro|granulo|Neutro", types, value=TRUE), collapse=", "), "\n")
}
