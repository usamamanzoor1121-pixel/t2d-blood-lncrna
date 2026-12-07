#!/usr/bin/env Rscript
# =============================================================================
# selection_aware_null.R — Stage 5: an in-sample null that includes SELECTION
# =============================================================================
# THE GAP THIS CLOSES
#
# Two nulls were already computed for each in-sample H-score:
#   * matched-length random gene sets (primary) - asks "better than arbitrary
#     genes?", but the observed signature was CHOSEN to separate these labels,
#     so beating this null in-sample is near-tautological;
#   * label permutation on a FIXED signature - asks "better than chance
#     labellings?", but it holds the gene selection fixed, so it too ignores the
#     selection step.
#
# Neither accounts for the fact that the top-N list was picked using the same
# labels it is then scored against. Nested cross-validation solves this properly,
# but the review's own threshold (n >= 30 per group) leaves four whole-blood
# cohorts - GSE280402 (8/8), GSE154881 (5/5), GSE153315 (20/10) and
# GSE184050 (25/33) - with no leak-free estimate at all.
#
# This null fixes that for those cohorts. Each iteration:
#   1. permutes the case/control labels,
#   2. RE-RUNS the differential-expression ranking on the permuted labels,
#   3. takes the top-N from that permuted ranking,
#   4. scores H against the permuted labels.
# The resulting distribution is what the entire select-then-score pipeline
# produces when there is no real group difference. An observed H above it is
# evidence that cannot be explained by selection on noise.
#
# WHY WELCH'S ONLY. Step 2 must run inside every iteration. Welch's t-test is
# vectorised over genes and costs milliseconds, so 1,000 iterations is routine.
# DESeq2/edgeR/limma-voom each take seconds to tens of seconds per fit, which
# would be 1,000x that - hours per cohort per length. Welch's is also the
# original manuscript's own method, so this is precisely the pipeline whose
# in-sample optimism most needs quantifying. The restriction is a computational
# constraint and is reported as one; it is not a claim that the other methods
# would behave the same way.
#
# Usage:
#   Rscript scripts/hobotnica/selection_aware_null.R [--iters 1000] [--cores 3]
# =============================================================================

suppressWarnings(suppressMessages({ library(Hobotnica); library(parallel) }))
source("scripts/lib/cohort_io.R")
source("scripts/hobotnica/hobotnica_core.R")

args <- commandArgs(trailingOnly = TRUE)
getopt <- function(f, d) { i <- which(args == f)
  if (length(i) && length(args) > i[1]) args[i[1] + 1L] else d }
N_ITERS <- as.integer(getopt("--iters", "1000"))
N_CORES <- as.integer(getopt("--cores", "3"))
OUT <- getopt("--out", "results/revised/hobotnica")
MASTER_SEED <- as.integer(getopt("--seed", "20261111"))
if ("--quick" %in% args) N_ITERS <- 50L
COHORT_ARG <- getopt("--cohorts", "")
COHORTS <- if (nzchar(COHORT_ARG)) strsplit(COHORT_ARG, ",")[[1]] else WHOLE_BLOOD_COHORTS

LENGTHS <- c(50L, 100L, 200L, 500L)
METRIC <- "euclidean"
ALPHA <- 0.05
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

cat("Stage 5: selection-aware in-sample null (Welch's t-test pipeline)\n")
cat("  iterations:", N_ITERS, " cores:", N_CORES, " seed:", MASTER_SEED, "\n\n")

harm <- load_harmonisation_map()

#' Vectorised Welch's t-test p-values for a genes x samples log-expression
#' matrix and a two-level grouping. Mirrors the Stage 2 implementation, which
#' tests/test_welch_equivalence.R showed reproduces the original Python/scipy
#' pipeline to ~1e-15.
welch_p <- function(L, is_case) {
  xc <- L[, is_case, drop = FALSE]; xk <- L[, !is_case, drop = FALSE]
  n1 <- ncol(xc); n2 <- ncol(xk)
  rv <- function(x) { n <- ncol(x); m <- rowMeans(x); rowSums((x - m)^2) / (n - 1) }
  m1 <- rowMeans(xc); m2 <- rowMeans(xk)
  v1 <- rv(xc); v2 <- rv(xk)
  se2 <- v1 / n1 + v2 / n2
  tst <- (m1 - m2) / sqrt(se2)
  dfw <- se2^2 / ((v1 / n1)^2 / (n1 - 1) + (v2 / n2)^2 / (n2 - 1))
  p <- 2 * pt(-abs(tst), dfw)
  p[!is.finite(se2) | se2 <= 0 | !is.finite(tst)] <- NA_real_
  list(p = p, lfc = m1 - m2)
}

rows <- list(); dist_rows <- list()

for (acc in COHORTS) {
  cat("==== ", acc, " ====\n", sep = "")
  uni <- stage2_gene_universe(acc, harm = harm)
  co <- load_cohort(acc, harm = harm, gene_subset = uni)
  L <- co$logmat                       # genes x samples, Stage 2 normalisation
  Xz <- t(co$zmat)
  eligible <- setdiff(rownames(L), co$zero_variance_genes)
  L <- L[eligible, , drop = FALSE]
  is_case <- co$labels == "T2D"
  n <- length(is_case)

  # Observed: rank by Welch's on the true labels, score top-N.
  obs <- welch_p(L, is_case)
  ord <- order(obs$p, -abs(obs$lfc), rownames(L))
  ranked <- rownames(L)[ord]

  for (N in LENGTHS) {
    if (length(ranked) < N) next
    h_obs <- h_score(Xz, ranked[seq_len(N)], co$labels, METRIC)

    # Selection-aware null: permute labels, RE-SELECT, score.
    seed <- derive_seed(MASTER_SEED, acc, "selnull", N, METRIC)
    set.seed(seed)
    perms <- matrix(NA_integer_, nrow = n, ncol = N_ITERS)
    for (j in seq_len(N_ITERS)) perms[, j] <- sample.int(n)
    one <- function(j) {
      idx <- perms[, j]
      pc <- is_case[idx]                       # permuted labels, sizes preserved
      if (sum(pc) < 2L || sum(!pc) < 2L) return(NA_real_)
      st <- welch_p(L, pc)
      o <- order(st$p, -abs(st$lfc), rownames(L))
      g <- rownames(L)[o[seq_len(N)]]
      lb <- factor(ifelse(pc, "T2D", "Control"), levels = c("Control", "T2D"))
      h_score(Xz, g, lb, METRIC)
    }
    t0 <- Sys.time()
    nullv <- if (N_CORES > 1L) {
      blocks <- split(seq_len(N_ITERS), cut(seq_len(N_ITERS), N_CORES, labels = FALSE))
      unlist(parallel::mclapply(blocks, function(ix) vapply(ix, one, numeric(1)),
                                mc.cores = N_CORES), use.names = FALSE)
    } else {
      vapply(seq_len(N_ITERS), one, numeric(1))
    }
    secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    nullv <- nullv[is.finite(nullv)]
    p_sel <- empirical_p(h_obs, nullv)

    rows[[length(rows) + 1L]] <- data.frame(
      cohort = acc, tissue = co$tissue, n_case = co$n_case, n_ctrl = co$n_ctrl,
      method = "welch_t", signature_length = N,
      h_observed = h_obs,
      sel_null_mean = mean(nullv), sel_null_sd = sd(nullv),
      sel_null_q95 = quantile(nullv, 0.95, names = FALSE),
      sel_null_max = max(nullv),
      z_vs_sel_null = if (sd(nullv) > 0) (h_obs - mean(nullv)) / sd(nullv) else NA_real_,
      p_selection_aware = p_sel, n_iters_used = length(nullv),
      p_floor = 1 / (1 + length(nullv)), seed = seed, seconds = secs,
      stringsAsFactors = FALSE)
    dist_rows[[length(dist_rows) + 1L]] <- data.frame(
      cohort = acc, signature_length = N, h_null = nullv,
      stringsAsFactors = FALSE)
    cat("  N=", N, ": H_obs=", signif(h_obs, 4),
        "  selection-aware null mean=", signif(mean(nullv), 4),
        " q95=", signif(quantile(nullv, .95, names = FALSE), 4),
        "  p=", signif(p_sel, 3), "  (", round(secs), "s)\n", sep = "")
  }
  rm(co, L, Xz); invisible(gc(verbose = FALSE))
}

res <- do.call(rbind, rows)
res$padj_within_cohort <- NA_real_
for (a in unique(res$cohort)) {
  i <- which(res$cohort == a)
  res$padj_within_cohort[i] <- p.adjust(res$p_selection_aware[i], method = "BH")
}
write.csv(res, file.path(OUT, "selection_aware_null.csv"), row.names = FALSE)
write.csv(do.call(rbind, dist_rows),
          file.path(OUT, "selection_aware_null_distributions.csv"), row.names = FALSE)

cat("\n", strrep("=", 100), "\n", sep = "")
cat("HOW MUCH OF THE IN-SAMPLE H-SCORE IS SELECTION ON NOISE?\n")
cat(strrep("=", 100), "\n", sep = "")
print(res[, c("cohort", "n_case", "n_ctrl", "signature_length", "h_observed",
              "sel_null_mean", "sel_null_q95", "z_vs_sel_null",
              "p_selection_aware", "padj_within_cohort")],
      row.names = FALSE, digits = 4)
cat("\nThe null mean is what the select-then-score pipeline yields with NO real\n")
cat("group difference. Where it is already high, a high observed H is largely\n")
cat("selection optimism, not separation.\n")
cat("\nanalyses with BH-adjusted selection-aware p < ", ALPHA, ": ",
    sum(res$padj_within_cohort < ALPHA, na.rm = TRUE), " of ", nrow(res), "\n", sep = "")
cat("\nwrote ", file.path(OUT, "selection_aware_null.csv"), "\n", sep = "")
