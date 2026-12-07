#!/usr/bin/env Rscript
# =============================================================================
# combat_seq_pooled.R — Stage 6: the pooled ComBat-seq comparison (review #5)
# =============================================================================
# "Avoiding batch correction is defensible, but without a ComBat-seq-style
#  side-by-side, readers cannot see how much of Tkachenko et al.'s 2,065 DEGs is
#  pooling-driven."
#
# This is a SENSITIVITY COMPARISON, never the primary design. The per-cohort
# meta-analysis remains primary for the reason the original manuscript gave and
# this revision still accepts: these cohorts differ in library preparation,
# platform and quantification pipeline, and ComBat-seq's additive-batch model
# cannot be verified across them.
#
# WHAT IT CAN AND CANNOT INCLUDE. ComBat-seq models raw integer counts, so:
#   * included: the whole-blood cohorts that have raw counts
#   * excluded: GSE184050 (pre-normalised counts - no raw counts exist) and
#     GSE185011 (FPKM, and PBMC rather than whole blood)
# The excluded cohorts are named in the output rather than quietly absent.
#
# CONFOUNDING NOTE. Cohort is almost perfectly confounded with study design
# here, so ComBat-seq is given the condition as a covariate (group = condition)
# to protect the contrast of interest. That is ComBat-seq's own documented
# usage, and it means the corrected counts cannot then be used to ask whether
# the condition effect exists independently of batch - only how large a pooled
# analysis makes it look. That asymmetry is the point of the comparison.
#
# Usage:  Rscript scripts/meta_analysis/combat_seq_pooled.R
# =============================================================================

suppressWarnings(suppressMessages({
  library(sva); library(edgeR); library(limma)
}))
source("scripts/lib/cohort_io.R")

OUT <- "results/revised/meta_analysis"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
IDMAP <- file.path(OUT, "gene_identity_map.csv.gz")

# Raw-count whole-blood cohorts only.
POOL <- setdiff(WHOLE_BLOOD_COHORTS, ALREADY_NORMALISED)
EXCLUDED <- list(
  GSE184050 = "pre-normalised counts; no raw counts exist, ComBat-seq needs integers",
  GSE185011 = "FPKM, and PBMC rather than whole blood (never pooled)")

cat("Stage 6: pooled ComBat-seq comparison (sensitivity analysis)\n")
cat("  pooled cohorts :", paste(POOL, collapse = ", "), "\n")
for (nm in names(EXCLUDED)) cat("  excluded       :", nm, "-", EXCLUDED[[nm]], "\n")

# --- canonical identifiers, from the Stage 6 map -----------------------------
idmap <- read.csv(IDMAP, stringsAsFactors = FALSE)

mats <- list(); metas <- list()
for (acc in POOL) {
  m <- read_expr_matrix(acc)
  md <- read_cohort_meta(acc)
  key <- idmap[idmap$cohort == acc, c("original_id", "canonical_id")]
  lut <- setNames(key$canonical_id, key$original_id)
  keep <- rownames(m) %in% names(lut)
  m <- m[keep, , drop = FALSE]
  rownames(m) <- unname(lut[rownames(m)])
  if (any(duplicated(rownames(m)))) {
    # Only possible when two analysed ids legitimately resolve to one gene.
    m <- rowsum(m, group = rownames(m), reorder = FALSE)
  }
  samples <- intersect(colnames(m), rownames(md))
  md <- md[samples, , drop = FALSE]
  m <- m[, samples, drop = FALSE]
  ok <- md$diagnosis %in% c("T2D", "Control")
  mats[[acc]] <- m[, ok, drop = FALSE]
  metas[[acc]] <- md[ok, , drop = FALSE]
  cat(sprintf("  %-11s %6d genes x %3d samples\n", acc, nrow(m), sum(ok)))
}

common <- Reduce(intersect, lapply(mats, rownames))
cat("\ncommon genes across pooled cohorts:", length(common), "\n")
if (length(common) < 1000) stop("too few common genes to pool meaningfully")

X <- do.call(cbind, lapply(POOL, function(a) mats[[a]][common, , drop = FALSE]))
batch <- factor(unlist(lapply(POOL, function(a) rep(a, ncol(mats[[a]])))))
cond <- factor(unlist(lapply(POOL, function(a)
  as.character(metas[[a]]$diagnosis))), levels = c("Control", "T2D"))
stopifnot(ncol(X) == length(batch), ncol(X) == length(cond))
cat("pooled matrix:", nrow(X), "genes x", ncol(X), "samples (",
    sum(cond == "T2D"), "T2D /", sum(cond == "Control"), "Control )\n")
print(table(batch, cond))

Xi <- round(X)
storage.mode(Xi) <- "integer"

# --- the pooled analysis, with and without ComBat-seq ------------------------
design <- model.matrix(~cond)
colnames(design) <- c("Intercept", "condT2D")

run_edger <- function(counts, label) {
  d <- edgeR::DGEList(counts = counts, group = cond)
  keep <- edgeR::filterByExpr(d, design = design)
  d <- d[keep, , keep.lib.sizes = FALSE]
  d <- edgeR::calcNormFactors(d)
  d <- edgeR::estimateDisp(d, design)
  qlf <- edgeR::glmQLFTest(edgeR::glmQLFit(d, design), coef = "condT2D")
  tt <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
  data.frame(gene = rownames(tt), log2FC = tt$logFC, pvalue = tt$PValue,
             padj = tt$FDR, analysis = label, stringsAsFactors = FALSE)
}

cat("\nrunning pooled edgeR WITHOUT batch correction ...\n")
naive <- run_edger(Xi, "pooled_no_correction")

cat("running ComBat-seq ...\n")
t0 <- Sys.time()
adj <- sva::ComBat_seq(counts = Xi, batch = batch, group = cond)
cat("  ComBat-seq took", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
    "s\n")
corrected <- run_edger(adj, "pooled_combat_seq")

# A design that models cohort as a fixed effect is the statistically
# conservative alternative to correcting the counts; reported alongside.
cat("running pooled edgeR with COHORT AS A COVARIATE ...\n")
des2 <- model.matrix(~batch + cond)
d <- edgeR::DGEList(counts = Xi, group = cond)
keep <- edgeR::filterByExpr(d, design = des2)
d <- edgeR::calcNormFactors(d[keep, , keep.lib.sizes = FALSE])
d <- edgeR::estimateDisp(d, des2)
qlf <- edgeR::glmQLFTest(edgeR::glmQLFit(d, des2), coef = "condT2D")
tt <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
covar <- data.frame(gene = rownames(tt), log2FC = tt$logFC, pvalue = tt$PValue,
                    padj = tt$FDR, analysis = "pooled_cohort_covariate",
                    stringsAsFactors = FALSE)

res <- rbind(naive, corrected, covar)
write.csv(res, gzfile(file.path(OUT, "pooled_combat_seq.csv.gz")), row.names = FALSE)

summ <- do.call(rbind, lapply(split(res, res$analysis), function(d) data.frame(
  analysis = d$analysis[1], n_genes = nrow(d),
  n_padj_lt_0.05 = sum(d$padj < 0.05, na.rm = TRUE),
  n_padj_lt_0.01 = sum(d$padj < 0.01, na.rm = TRUE),
  median_abs_log2FC = median(abs(d$log2FC), na.rm = TRUE),
  stringsAsFactors = FALSE)))
summ$pooled_cohorts <- paste(POOL, collapse = ";")
summ$excluded_cohorts <- paste(names(EXCLUDED), collapse = ";")
summ$note <- "sensitivity analysis; the per-cohort meta-analysis remains primary"
write.csv(summ, file.path(OUT, "pooled_combat_seq_summary.csv"), row.names = FALSE)

cat("\n", strrep("=", 78), "\n", sep = "")
cat("HOW MUCH OF A POOLED RESULT IS POOLING-DRIVEN?\n")
cat(strrep("=", 78), "\n", sep = "")
print(summ[, c("analysis", "n_genes", "n_padj_lt_0.05", "n_padj_lt_0.01",
               "median_abs_log2FC")], row.names = FALSE)
cat("\nCompare with the per-cohort meta-analysis in meta_track_summary.csv.\n")
cat("A pooled analysis treats", ncol(X), "samples as one experiment; the\n")
cat("meta-analysis treats them as", length(POOL), "experiments and requires the\n")
cat("effect to hold in each. The gap between the two counts is the quantity\n")
cat("review item 5 asks to see.\n")
cat("\nwrote ", file.path(OUT, "pooled_combat_seq.csv.gz"), "\n", sep = "")
