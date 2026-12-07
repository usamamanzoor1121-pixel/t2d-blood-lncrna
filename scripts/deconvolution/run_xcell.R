#!/usr/bin/env Rscript
# =============================================================================
# run_xcell.R — cell-composition estimation per cohort (review item 3 / Phase 2)
# =============================================================================
# WHAT THIS IS, PRECISELY
#   xCell (Aran et al. 2017) scores 64 cell types per sample by rank-based
#   single-sample gene-set enrichment, then applies its own spillover
#   compensation. Critically for this study, its panel INCLUDES Neutrophils —
#   the specific deficiency the review objects to in LM22 ("Not LM22 or PBMC
#   matrices (no neutrophils)", Phase 2.1).
#
#   xCell scores are ENRICHMENT SCORES, NOT PROPORTIONS. xCell's own authors are
#   explicit that the scores are comparable across samples for the same cell
#   type, but are not fractions and do not sum to 1. Every output here is
#   therefore labelled as an enrichment score, and is only ever used
#   within-cohort (for PCA and as a DE covariate), never as a reported "cell
#   fraction" and never compared across cohorts as an absolute value.
#
# WHY NOT THE REVIEW'S TIER 1 / TIER 2
#   tier 1 (custom CIBERSORTx matrix from a single-cell whole-blood atlas) needs
#   a personal CIBERSORTx licence token this session cannot create, and no Docker
#   is installed — see docs/decision_reports/cibersortx_access.md.
#   tier 2 (xCell 2.0) cannot be installed here: it targets a much newer
#   R/Bioconductor than the R 4.1.2 / Bioc 3.14 available, and upgrading R in this
#   WSL image requires privileges this session does not have. Recorded, not
#   silently substituted.
#   This run is therefore between tiers 2 and 3: a real reference-based method
#   whose panel does include granulocytes, but not a custom single-cell reference.
#
# NORMALISATION
#   Matches the DE step exactly (median-of-ratios then log2(x+1) for count
#   cohorts; log2(x+1) only for already-normalised cohorts), per the review's
#   "estimate proportions per sample on the same normalized matrices used for DEG
#   testing" (Phase 2.2).
#
# Usage: Rscript scripts/deconvolution/run_xcell.R [outdir]
# =============================================================================

suppressWarnings(suppressMessages({
  library(methods)
  library(xCell)
}))

args <- commandArgs(trailingOnly = TRUE)
OUTDIR <- if (length(args) >= 1L) args[1] else "results/revised/deconvolution"
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

COHORTS <- c("GSE221521", "GSE280402", "GSE154881", "GSE153315",
             "GSE185011", "GSE184050", "GSE181143", "GSE114192")
ALREADY_NORMALISED <- c("GSE185011", "GSE184050")
TISSUE_NOTE <- c(GSE185011 = "PBMC (mononuclear only; granulocyte scores are not interpretable)")

read_expr <- function(acc) {
  path <- file.path("data/processed", paste0(acc, "_expr.csv"))
  hdr <- gsub('^"|"$', "", strsplit(readLines(path, n = 1L), ",")[[1]])
  if (!nzchar(hdr[1])) hdr[1] <- "gene_id"
  raw <- read.csv(path, header = FALSE, skip = 1L, col.names = hdr,
                  check.names = FALSE, stringsAsFactors = FALSE)
  g <- as.character(raw[[1]])
  m <- as.matrix(raw[, -1, drop = FALSE])
  storage.mode(m) <- "double"
  rownames(m) <- g
  if (any(duplicated(g))) m <- rowsum(m, group = rownames(m), reorder = FALSE)
  m[!is.na(rownames(m)) & rownames(m) != "", , drop = FALSE]
}

median_of_ratios <- function(counts) {
  lc <- log(counts); lc[!is.finite(lc)] <- NA
  gm <- rowMeans(lc, na.rm = TRUE); ok <- is.finite(gm)
  ratios <- sweep(lc[ok, , drop = FALSE], 1, gm[ok], "-")
  sf <- exp(apply(ratios, 2, median, na.rm = TRUE))
  sf[!is.finite(sf) | sf == 0] <- 1
  sweep(counts, 2, sf, "/")
}

all_scores <- list()
manifest <- list()

for (acc in COHORTS) {
  cat("\n==== ", acc, " ====\n", sep = "")
  expr <- read_expr(acc)
  meta <- read.csv(file.path("data/processed", paste0(acc, "_meta.csv")),
                   check.names = FALSE, stringsAsFactors = FALSE)
  names(meta)[1] <- "sample_id"
  samples <- intersect(colnames(expr), meta$sample_id)
  expr <- expr[, samples, drop = FALSE]
  rownames(meta) <- meta$sample_id

  e <- if (acc %in% ALREADY_NORMALISED) expr else median_of_ratios(expr)
  el <- log2(e + 1)
  cat("  input: ", nrow(el), " genes x ", ncol(el), " samples\n", sep = "")

  t0 <- Sys.time()
  # rnaseq = TRUE selects xCell's RNA-seq calibration. parallel.sz is kept small
  # deliberately: this machine has 16 GB and ssGSEA over ~60k genes is memory
  # hungry, and a swap storm would be slower than running narrower.
  sc <- xCell::xCellAnalysis(el, rnaseq = TRUE, parallel.sz = 2)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat("  xCell done in ", round(secs, 1), "s -> ", nrow(sc), " scores\n", sep = "")

  df <- as.data.frame(t(sc), check.names = FALSE)
  df$sample_id <- rownames(df)
  df$cohort <- acc
  df$diagnosis <- meta[df$sample_id, "diagnosis"]
  df$tissue_note <- if (acc %in% names(TISSUE_NOTE)) TISSUE_NOTE[[acc]] else "whole blood"
  all_scores[[acc]] <- df
  manifest[[acc]] <- list(n_samples = ncol(el), n_genes_in = nrow(el),
                          n_scores = nrow(sc), seconds = secs)
}

# Long format keeps every cohort's own score set intact even though xCell returns
# the same 67 rows for each; wide-per-cohort files would invite the cross-cohort
# comparison the scores do not support.
common <- Reduce(intersect, lapply(all_scores, names))
combined <- do.call(rbind, lapply(all_scores, function(d) d[, common, drop = FALSE]))
out_path <- file.path(OUTDIR, "xcell_scores_per_sample.csv")
write.csv(combined, out_path, row.names = FALSE)
cat("\nwrote ", out_path, " (", nrow(combined), " samples x ",
    length(common), " columns)\n", sep = "")

json <- c("{", paste0(
  vapply(names(manifest), function(a) {
    m <- manifest[[a]]
    sprintf('  "%s": {"n_samples": %d, "n_genes_in": %d, "n_scores": %d, "seconds": %.1f}',
            a, m$n_samples, m$n_genes_in, m$n_scores, m$seconds)
  }, character(1)), collapse = ",\n"),
  "}")
writeLines(c(json[1], json[2], json[3]),
           file.path(OUTDIR, "xcell_run_manifest.json"))
cat("xCell version:", as.character(packageVersion("xCell")),
    "| GSVA:", as.character(packageVersion("GSVA")), "\n")
