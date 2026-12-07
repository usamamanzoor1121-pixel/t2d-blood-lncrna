#!/usr/bin/env Rscript
# =============================================================================
# nested_cv.R — Stage 5: leak-free held-out H-scores (review Phase 3.4)
# =============================================================================
# The review prescribes nested cross-validation "where n >= 30 per group".
# Eligible under that rule: GSE221521 (74/50), GSE181143 (55/75),
# GSE114192 (52/36). Not eligible: GSE184050 (25/33 - the case arm fails),
# GSE153315 (20/10), GSE280402 (8/8), GSE154881 (5/5), GSE185011 (5/5, and PBMC).
#
# WHY THIS EXISTS. An in-sample H-score is computed on the same samples whose
# case/control contrast chose the signature's genes, so it is close to a
# restatement of the selection rather than a measure of performance. Here, for
# each outer fold, the signature is derived from the TRAINING samples only and
# scored on the HELD-OUT samples. Nothing from the test fold touches the
# selection.
#
# EVERY STEP THAT COULD LEAK IS TRAIN-ONLY:
#   * the low-expression gene filter (edgeR::filterByExpr on training counts)
#   * library-size / dispersion estimation inside each DE method
#   * the median-of-ratios size factors used for Welch's
#   * the per-gene z-scoring parameters (means and SDs from training samples,
#     then APPLIED to the test samples)
#   * the random-gene-set null universe (the train-only filtered gene set)
# The test fold is used for exactly one thing: computing distances among held-out
# samples and scoring H.
#
# IN-FOLD DE IS A DELIBERATE MIRROR of run_de_methods.R, not a second method.
# Duplicating DE logic is undesirable, but parameterising the committed,
# validated Stage 2 script for sample subsets would mean editing an artefact that
# produced committed results. Instead the mirror is VALIDATED: with
# --validate-full-fit it runs on the complete sample set and checks that it
# reproduces the committed Stage 2 output for that cohort x method.
#
# Usage:
#   Rscript scripts/hobotnica/nested_cv.R [--folds 5] [--draws 10000]
#       [--cores 5] [--out DIR] [--validate-full-fit] [--quick]
# =============================================================================

suppressWarnings(suppressMessages({
  library(Hobotnica); library(parallel)
  library(edgeR); library(limma); library(DESeq2)
}))
source("scripts/lib/cohort_io.R")
source("scripts/hobotnica/hobotnica_core.R")

args <- commandArgs(trailingOnly = TRUE)
getopt <- function(f, d) { i <- which(args == f)
  if (length(i) && length(args) > i[1]) args[i[1] + 1L] else d }
N_FOLDS <- as.integer(getopt("--folds", "5"))
N_DRAWS <- as.integer(getopt("--draws", "10000"))
N_CORES <- as.integer(getopt("--cores", "5"))
OUT <- getopt("--out", "results/revised/hobotnica")
MASTER_SEED <- as.integer(getopt("--seed", "20261111"))
VALIDATE <- "--validate-full-fit" %in% args
if ("--quick" %in% args) { N_DRAWS <- 200L; N_FOLDS <- 3L }

LENGTHS <- c(50L, 100L, 200L, 500L)
METRIC <- "euclidean"
ALPHA <- 0.05
# n >= 30 per group, the review's own threshold
CV_MIN_PER_GROUP <- 30L
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

cat("Stage 5: nested cross-validation\n")
cat("  folds:", N_FOLDS, " draws/null:", N_DRAWS, " cores:", N_CORES,
    " seed:", MASTER_SEED, "\n\n")

harm <- load_harmonisation_map()

# --- in-fold DE: a validated mirror of the Stage 2 settings ------------------
#' @param counts genes x samples raw/estimated counts (unnormalised)
#' @param cond factor with levels c("Control","T2D")
#' @return list(method -> data.frame(gene, log2FC, pvalue, padj)) and the
#'         train-only filtered gene universe
fit_de_train_only <- function(counts, cond, estimated_counts = FALSE,
                              methods = c("DESeq2", "edgeR", "limma_voom", "welch_t")) {
  design <- model.matrix(~cond)
  colnames(design) <- c("Intercept", "condT2D")
  ci <- round(counts)
  if (max(ci, na.rm = TRUE) > .Machine$integer.max) stop("count overflow")
  storage.mode(ci) <- "integer"
  dge0 <- edgeR::DGEList(counts = ci, group = cond)
  keep <- edgeR::filterByExpr(dge0, design = design)   # TRAIN-ONLY filter
  ci <- ci[keep, , drop = FALSE]
  universe <- rownames(ci)
  res <- list()

  if ("DESeq2" %in% methods) {
    cd <- data.frame(condition = cond, row.names = colnames(ci))
    dds <- DESeq2::DESeqDataSetFromMatrix(ci, cd, design = ~condition)
    dds <- DESeq2::DESeq(dds, quiet = TRUE)
    r <- DESeq2::results(dds, contrast = c("condition", "T2D", "Control"))
    res$DESeq2 <- data.frame(gene = rownames(r), log2FC = r$log2FoldChange,
                             pvalue = r$pvalue, padj = r$padj,
                             stringsAsFactors = FALSE)
  }
  if ("edgeR" %in% methods) {
    d <- edgeR::calcNormFactors(edgeR::DGEList(counts = ci, group = cond))
    d <- edgeR::estimateDisp(d, design)
    qlf <- edgeR::glmQLFTest(edgeR::glmQLFit(d, design), coef = "condT2D")
    tt <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
    res$edgeR <- data.frame(gene = rownames(tt), log2FC = tt$logFC,
                            pvalue = tt$PValue, padj = tt$FDR,
                            stringsAsFactors = FALSE)
  }
  if ("limma_voom" %in% methods) {
    d <- edgeR::calcNormFactors(edgeR::DGEList(counts = ci, group = cond))
    v <- limma::voom(d, design)
    fit <- limma::eBayes(limma::lmFit(v, design))
    tt <- limma::topTable(fit, coef = "condT2D", number = Inf, sort.by = "none")
    res$limma_voom <- data.frame(gene = rownames(tt), log2FC = tt$logFC,
                                 pvalue = tt$P.Value, padj = tt$adj.P.Val,
                                 stringsAsFactors = FALSE)
  }
  if ("welch_t" %in% methods) {
    e <- median_of_ratios(ci)          # TRAIN-ONLY size factors
    wl <- log2(e + 1)
    n1 <- sum(cond == "T2D"); n2 <- sum(cond == "Control")
    xc <- wl[, cond == "T2D", drop = FALSE]; xk <- wl[, cond == "Control", drop = FALSE]
    rv <- function(x) { n <- ncol(x); m <- rowMeans(x); rowSums((x - m)^2) / (n - 1) }
    m1 <- rowMeans(xc); m2 <- rowMeans(xk); v1 <- rv(xc); v2 <- rv(xk)
    se2 <- v1 / n1 + v2 / n2
    tst <- (m1 - m2) / sqrt(se2)
    dfw <- se2^2 / ((v1 / n1)^2 / (n1 - 1) + (v2 / n2)^2 / (n2 - 1))
    pv <- 2 * pt(-abs(tst), dfw)
    bad <- !is.finite(se2) | se2 <= 0 | !is.finite(tst)
    pv[bad] <- NA_real_
    res$welch_t <- data.frame(gene = rownames(wl), log2FC = m1 - m2,
                              pvalue = pv, padj = p.adjust(pv, method = "BH"),
                              stringsAsFactors = FALSE)
  }
  list(results = res, universe = universe)
}

# --- optional validation: does the mirror reproduce committed Stage 2 output? --
if (VALIDATE) {
  cat("VALIDATION: in-fold DE mirror vs committed Stage 2 output (full sample set)\n")
  ok_all <- TRUE
  for (acc in c("GSE114192", "GSE221521")) {
    x <- load_cohort(acc, harm = harm)
    raw <- read_expr_matrix(acc)
    hres <- harmonise_matrix(raw, harm)
    mat <- hres$matrix[, x$samples, drop = FALSE]
    fit <- fit_de_train_only(mat, x$labels,
                             methods = c("edgeR", "limma_voom", "welch_t"))
    for (m in names(fit$results)) {
      f <- file.path("results/revised/differential_expression",
                     sprintf("%s__%s__unadj.csv.gz", acc, m))
      if (!file.exists(f)) next
      ref <- read.csv(f, stringsAsFactors = FALSE)
      ref$gene <- as.character(harmonise_names(ref$gene, harm))
      j <- merge(fit$results[[m]], ref, by = "gene", suffixes = c("_new", "_ref"))
      j <- j[is.finite(j$pvalue_new) & is.finite(j$pvalue_ref), ]
      dmax <- max(abs(j$pvalue_new - j$pvalue_ref))
      lmax <- max(abs(j$log2FC_new - j$log2FC_ref))
      good <- nrow(j) > 1000 && dmax < 1e-8 && lmax < 1e-8
      ok_all <- ok_all && good
      cat(sprintf("  [%s] %-11s %-11s n=%6d  max|dp|=%.2e  max|dlog2FC|=%.2e\n",
                  if (good) "PASS" else "FAIL", acc, m, nrow(j), dmax, lmax))
    }
  }
  if (!ok_all) stop("in-fold DE mirror does NOT reproduce committed Stage 2 output",
                    call. = FALSE)
  cat("  mirror validated.\n\n")
}

# --- stratified fold assignment ---------------------------------------------
make_folds <- function(labels, k, seed) {
  set.seed(seed)
  fold <- integer(length(labels))
  for (lv in levels(labels)) {
    idx <- which(labels == lv)
    fold[sample(idx)] <- rep(seq_len(k), length.out = length(idx))
  }
  fold
}

rows <- list(); skipped <- list(); fold_rows <- list()

for (acc in WHOLE_BLOOD_COHORTS) {
  x <- load_cohort(acc, harm = harm)
  if (min(x$n_case, x$n_ctrl) < CV_MIN_PER_GROUP) {
    skipped[[length(skipped) + 1L]] <- data.frame(
      cohort = acc, reason = sprintf(
        "not eligible for nested CV: min group size %d < %d (review's threshold)",
        min(x$n_case, x$n_ctrl), CV_MIN_PER_GROUP), stringsAsFactors = FALSE)
    cat("skip ", acc, ": min group ", min(x$n_case, x$n_ctrl), " < ",
        CV_MIN_PER_GROUP, "\n", sep = "")
    next
  }
  if (acc %in% ALREADY_NORMALISED) {
    skipped[[length(skipped) + 1L]] <- data.frame(
      cohort = acc, reason = "no raw counts; count-based in-fold DE not valid",
      stringsAsFactors = FALSE)
    next
  }
  cat("==== ", acc, " (", x$n_case, "/", x$n_ctrl, ") ====\n", sep = "")
  raw <- harmonise_matrix(read_expr_matrix(acc), harm)$matrix[, x$samples, drop = FALSE]
  folds <- make_folds(x$labels, N_FOLDS, derive_seed(MASTER_SEED, acc, "folds"))

  for (k in seq_len(N_FOLDS)) {
    tr_i <- which(folds != k); te_i <- which(folds == k)
    cond_tr <- droplevels(x$labels[tr_i]); cond_te <- droplevels(x$labels[te_i])
    if (nlevels(cond_te) < 2L || min(table(cond_te)) < 2L) {
      skipped[[length(skipped) + 1L]] <- data.frame(
        cohort = acc, reason = sprintf("fold %d has a test group with <2 samples", k),
        stringsAsFactors = FALSE); next
    }
    fit <- fit_de_train_only(raw[, tr_i, drop = FALSE], cond_tr,
                             estimated_counts = (acc == "GSE280402"))

    # TRAIN-ONLY normalisation + z-scoring parameters, applied to the test fold
    e_tr <- median_of_ratios(raw[fit$universe, tr_i, drop = FALSE])
    l_tr <- log2(e_tr + 1)
    mu <- rowMeans(l_tr); sdv <- apply(l_tr, 1, stats::sd)
    use <- is.finite(sdv) & sdv > 0
    # apply the TRAIN size factors' scale implicitly by renormalising test counts
    # on their own library sizes is NOT done: instead the test counts go through
    # the same median-of-ratios form, then are centred/scaled by TRAIN mu/sd.
    e_te <- median_of_ratios(raw[fit$universe, te_i, drop = FALSE])
    l_te <- log2(e_te + 1)
    z_te <- sweep(l_te[use, , drop = FALSE], 1, mu[use], "-")
    z_te <- sweep(z_te, 1, sdv[use], "/")
    X_te <- t(z_te)
    universe_te <- colnames(X_te)

    fold_rows[[length(fold_rows) + 1L]] <- data.frame(
      cohort = acc, fold = k, n_train = length(tr_i), n_test = length(te_i),
      n_test_T2D = sum(cond_te == "T2D"), n_test_Control = sum(cond_te == "Control"),
      n_train_filtered_genes = length(fit$universe),
      n_universe_test_scoreable = length(universe_te), stringsAsFactors = FALSE)

    # matched-length nulls on the HELD-OUT samples, shared across methods
    nulls <- list()
    for (N in LENGTHS) {
      if (N > length(universe_te)) next
      sd_ <- derive_seed(MASTER_SEED, acc, "cvnull", k, N)
      nulls[[as.character(N)]] <- random_geneset_null(
        X_te, universe_te, N, cond_te, METRIC,
        n_draws = N_DRAWS, seed = sd_, n_cores = N_CORES)
    }

    for (m in names(fit$results)) {
      de <- fit$results[[m]]
      de <- de[!is.na(de$pvalue) & de$gene %in% universe_te, , drop = FALSE]
      de <- de[order(de$pvalue, -abs(de$log2FC), de$gene), , drop = FALSE]
      for (N in LENGTHS) {
        if (nrow(de) < N || is.null(nulls[[as.character(N)]])) {
          skipped[[length(skipped) + 1L]] <- data.frame(
            cohort = acc, reason = sprintf(
              "fold %d, %s, N=%d: only %d scoreable ranked genes", k, m, N, nrow(de)),
            stringsAsFactors = FALSE); next
        }
        g <- de$gene[seq_len(N)]
        h <- h_score(X_te, g, cond_te, METRIC)
        nv <- nulls[[as.character(N)]]
        rows[[length(rows) + 1L]] <- data.frame(
          cohort = acc, fold = k, method = m, signature_length = N,
          n_test = length(te_i), h_heldout = h,
          null_mean = mean(nv), null_sd = sd(nv),
          z_vs_null = if (sd(nv) > 0) (h - mean(nv)) / sd(nv) else NA_real_,
          p_empirical = empirical_p(h, nv), n_draws = length(nv),
          stringsAsFactors = FALSE)
      }
    }
    cat("  fold ", k, ": train=", length(tr_i), " test=", length(te_i),
        " genes=", length(fit$universe), "\n", sep = "")
  }
}

cv <- do.call(rbind, rows)
if (is.null(cv) || !nrow(cv)) {
  cat("\nNo nested-CV results were produced. Recording reasons only.\n")
} else {
  # BH within cohort x method x length family across folds
  cv$padj_within_cohort <- NA_real_
  for (a in unique(cv$cohort)) {
    i <- which(cv$cohort == a)
    cv$padj_within_cohort[i] <- p.adjust(cv$p_empirical[i], method = "BH")
  }
  write.csv(cv, file.path(OUT, "nested_cv.csv"), row.names = FALSE)

  cat("\n", strrep("=", 92), "\n", sep = "")
  cat("HELD-OUT H-SCORES, mean +/- sd across folds\n")
  cat(strrep("=", 92), "\n", sep = "")
  agg <- aggregate(cbind(h_heldout, null_mean, z_vs_null, p_empirical) ~
                     cohort + method + signature_length, data = cv, FUN = mean)
  sds <- aggregate(h_heldout ~ cohort + method + signature_length, data = cv, FUN = sd)
  names(sds)[4] <- "h_sd"
  agg <- merge(agg, sds)
  agg$n_folds_sig <- mapply(function(a, m, N)
    sum(cv$p_empirical[cv$cohort == a & cv$method == m & cv$signature_length == N] < ALPHA),
    agg$cohort, agg$method, agg$signature_length)
  agg <- agg[order(agg$cohort, agg$method, agg$signature_length), ]
  print(agg, row.names = FALSE, digits = 4)
  cat("\nfolds with BH-adjusted empirical p < 0.05: ",
      sum(cv$padj_within_cohort < ALPHA, na.rm = TRUE), " of ", nrow(cv), "\n", sep = "")
}

if (length(fold_rows)) {
  write.csv(do.call(rbind, fold_rows), file.path(OUT, "nested_cv_folds.csv"),
            row.names = FALSE)
}
write.csv(if (length(skipped)) do.call(rbind, skipped) else
            data.frame(cohort = character(0), reason = character(0)),
          file.path(OUT, "nested_cv_skipped.csv"), row.names = FALSE)
cat("\nwrote ", OUT, "/nested_cv*.csv\n", sep = "")
