#!/usr/bin/env Rscript
# =============================================================================
# sex_contrast_de.R — Stage 7: the ONE new differential-expression contrast
# =============================================================================
# WHY THIS EXISTS. Stage 7 needs a technical positive control: a contrast whose
# true answer is known independently of anything in this project, so that
# failing to recover it would mean the machinery is broken. Sex-differential
# expression is that contrast. XIST is higher in females; the Y-linked genes
# (RPS4Y1, DDX3Y, KDM5D, UTY, EIF1AY, USP9Y, TXLNGY, NLGN4Y) are expressed
# essentially only in males. These are the largest and least ambiguous
# expression differences in human blood.
#
# Stage 2 only ever ran T2D vs Control, so this contrast does not exist and has
# to be computed. It is the only new DE in Stage 7.
#
# WHAT IS REUSED, DELIBERATELY. The loader, the normalisation and the Welch's
# implementation are the committed Stage 2 ones (scripts/lib/cohort_io.R;
# tests/test_welch_equivalence.R validates the Welch code to 1e-8 against the
# original Python/scipy pipeline). Using a different implementation here would
# test a different pipeline from the one under validation, which would defeat
# the purpose. Only the LABEL changes: sex instead of diagnosis.
#
# Nothing in results/revised/differential_expression/ is read for its T2D
# values or modified in any way.
#
# Usage:  Rscript scripts/stage7/sex_contrast_de.R
# =============================================================================

suppressWarnings(suppressMessages({ library(stats) }))
source("scripts/lib/cohort_io.R")

OUT <- "results/revised/stage7"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
COVAR <- "results/revised/metadata/per_sample_covariates.csv"
MIN_PER_GROUP <- 5L

cat("Stage 7: sex contrast (technical positive control)\n")
cat("  reusing the committed Stage 2 loader, normalisation and Welch's test;\n")
cat("  only the label differs. No T2D result is recomputed.\n\n")

harm <- load_harmonisation_map()
cv <- read.csv(COVAR, stringsAsFactors = FALSE)

#' Welch's t-test per gene, identical in form to run_de_methods.R's welch_t arm.
welch_rows <- function(wl, grp, lvl) {
  x1 <- wl[, grp == lvl[2], drop = FALSE]
  x2 <- wl[, grp == lvl[1], drop = FALSE]
  n1 <- ncol(x1); n2 <- ncol(x2)
  rv <- function(x) { n <- ncol(x); m <- rowMeans(x); rowSums((x - m)^2) / (n - 1) }
  m1 <- rowMeans(x1); m2 <- rowMeans(x2)
  v1 <- rv(x1); v2 <- rv(x2)
  se2 <- v1 / n1 + v2 / n2
  tst <- (m1 - m2) / sqrt(se2)
  dfw <- se2^2 / ((v1 / n1)^2 / (n1 - 1) + (v2 / n2)^2 / (n2 - 1))
  pv <- 2 * pt(-abs(tst), dfw)
  bad <- !is.finite(se2) | se2 <= 0 | !is.finite(tst)
  pv[bad] <- NA_real_
  data.frame(gene = rownames(wl), log2FC = m1 - m2, stat = tst, pvalue = pv,
             padj = p.adjust(pv, method = "BH"), stringsAsFactors = FALSE)
}

rows <- list(); skipped <- list()

for (acc in WHOLE_BLOOD_COHORTS) {
  sub <- cv[cv$cohort == acc & !is.na(cv$sex) & nzchar(cv$sex), , drop = FALSE]
  if (!nrow(sub) || length(unique(sub$sex)) < 2L ||
      min(table(sub$sex)) < MIN_PER_GROUP) {
    skipped[[length(skipped) + 1L]] <- data.frame(
      cohort = acc, n_with_sex = nrow(sub),
      reason = if (!nrow(sub)) "no sample has a sex annotation"
               else sprintf("smallest sex group is %d (< %d required)",
                            min(table(sub$sex)), MIN_PER_GROUP),
      stringsAsFactors = FALSE)
    next
  }

  # Score on Stage 2's own gene universe, so the object analysed here is the
  # same one the T2D analysis used (median-of-ratios size factors depend on
  # which genes inform them).
  uni <- stage2_gene_universe(acc, harm = harm)
  raw <- read_expr_matrix(acc)
  hres <- harmonise_matrix(raw, harm)
  mat <- hres$matrix
  mat <- mat[rownames(mat) %in% uni, , drop = FALSE]

  keep <- intersect(colnames(mat), sub$sample_id)
  mat <- mat[, keep, drop = FALSE]
  sex <- factor(sub$sex[match(keep, sub$sample_id)])
  if (nlevels(sex) < 2L || min(table(sex)) < MIN_PER_GROUP) next

  wl <- normalise_for_analysis(mat, acc)
  nz <- apply(wl, 1, function(r) stats::sd(r) > 0)
  wl <- wl[nz, , drop = FALSE]

  lvl <- levels(sex)
  de <- welch_rows(wl, sex, lvl)
  de$cohort <- acc
  de$contrast <- sprintf("%s_vs_%s", lvl[2], lvl[1])
  de$n_group1 <- sum(sex == lvl[1]); de$n_group2 <- sum(sex == lvl[2])
  rows[[length(rows) + 1L]] <- de

  cat(sprintf("  %-11s %5d samples (%s=%d, %s=%d), %6d genes tested\n",
              acc, length(keep), lvl[1], sum(sex == lvl[1]),
              lvl[2], sum(sex == lvl[2]), nrow(de)))
}

if (!length(rows)) stop("no cohort had usable sex metadata")
res <- do.call(rbind, rows)
write.csv(res, gzfile(file.path(OUT, "sex_contrast_de.csv.gz")), row.names = FALSE)

sk <- if (length(skipped)) do.call(rbind, skipped) else
  data.frame(cohort = character(0), n_with_sex = integer(0), reason = character(0))
write.csv(sk, file.path(OUT, "sex_contrast_skipped.csv"), row.names = FALSE)

cat("\ncohorts without usable sex metadata (recorded, not omitted):\n")
if (nrow(sk)) print(sk, row.names = FALSE) else cat("  none\n")
cat("\nwrote ", file.path(OUT, "sex_contrast_de.csv.gz"), "\n", sep = "")
