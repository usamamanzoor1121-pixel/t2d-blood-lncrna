#!/usr/bin/env Rscript
# =============================================================================
# test_welch_equivalence.R
# =============================================================================
# PURPOSE
#   Proves that the R Welch's t-test implementation added in
#   scripts/differential_expression/run_de_methods.R reproduces the ORIGINAL
#   Python implementation (02_meta_analysis_deg.py, scipy.stats.ttest_ind with
#   equal_var=FALSE) to floating-point tolerance.
#
#   This matters because the revision re-runs Welch's inside a new R harness so
#   that all four DE methods share one sample set and one gene universe. Unless
#   that re-implementation is shown to agree with the published pipeline, every
#   cross-method comparison downstream rests on an unverified rewrite.
#
# WHAT IS HELD CONSTANT
#   The test deliberately applies the ORIGINAL pipeline's own gene filter
#   (row sum > 0 over the case+control columns) rather than the revision's
#   harmonised edgeR::filterByExpr universe, so the only thing that can differ
#   between the two sides is the t-test/normalisation arithmetic itself. (The
#   harmonised filter legitimately shifts median-of-ratios size factors a little,
#   which would otherwise be confounded with implementation differences.)
#
# EXPECTED OUTPUT
#   For every cohort tested: max |Δlog2FC| and max |Δp| below TOL_* and a
#   correlation of 1.000. Exits 0 on success, 1 on any failure.
#
# USAGE
#   Rscript tests/test_welch_equivalence.R            # default cohort set
#   Rscript tests/test_welch_equivalence.R GSE154881  # one cohort
# =============================================================================

TOL_LFC   <- 1e-8    # log2 fold-change absolute agreement
TOL_PVAL  <- 1e-8    # p-value absolute agreement
MIN_CORR  <- 0.9999999

args <- commandArgs(trailingOnly = TRUE)
cohorts <- if (length(args)) args else c("GSE154881", "GSE185011", "GSE153315", "GSE280402")

PY_RESULTS <- "data/tables/per_cohort_deg_all.csv"
if (!file.exists(PY_RESULTS)) {
  stop("missing ", PY_RESULTS, " — the original pipeline's committed per-cohort output ",
       "is required as the reference for this test", call. = FALSE)
}
py_all <- read.csv(PY_RESULTS, stringsAsFactors = FALSE)

# Cohorts the original pipeline treated as already normalised (log2 only, no
# size-factor step). Mirrors ALREADY_NORMALISED in 02_meta_analysis_deg.py.
ALREADY_NORMALISED <- c("GSE185011", "GSE184050")

read_expr <- function(path) {
  hdr <- strsplit(readLines(path, n = 1L), ",")[[1]]
  hdr <- gsub('^"|"$', "", hdr)
  if (!nzchar(hdr[1])) hdr[1] <- "gene_id"
  raw <- read.csv(path, header = FALSE, skip = 1L, col.names = hdr,
                  check.names = FALSE, stringsAsFactors = FALSE)
  genes <- as.character(raw[[1]])
  m <- as.matrix(raw[, -1, drop = FALSE])
  storage.mode(m) <- "double"
  rownames(m) <- genes
  if (any(duplicated(genes))) m <- rowsum(m, group = rownames(m), reorder = FALSE)
  m[!is.na(rownames(m)) & rownames(m) != "", , drop = FALSE]
}

# --- the two functions under test, copied verbatim in behaviour from ---------
# --- scripts/differential_expression/run_de_methods.R -----------------------
row_vars <- function(x) {
  n <- ncol(x); m <- rowMeans(x)
  rowSums((x - m)^2) / (n - 1)
}
median_of_ratios <- function(counts) {
  lc <- log(counts)
  lc[!is.finite(lc)] <- NA
  gm <- rowMeans(lc, na.rm = TRUE)
  ok <- is.finite(gm)
  ratios <- sweep(lc[ok, , drop = FALSE], 1, gm[ok], "-")
  sf <- exp(apply(ratios, 2, median, na.rm = TRUE))
  sf[!is.finite(sf) | sf == 0] <- 1
  sweep(counts, 2, sf, "/")
}
welch <- function(wl, n_case, n_ctrl) {
  x_case <- wl[, seq_len(n_case), drop = FALSE]
  x_ctrl <- wl[, n_case + seq_len(n_ctrl), drop = FALSE]
  m1 <- rowMeans(x_case); m2 <- rowMeans(x_ctrl)
  v1 <- row_vars(x_case);  v2 <- row_vars(x_ctrl)
  se2 <- v1 / n_case + v2 / n_ctrl
  tstat <- (m1 - m2) / sqrt(se2)
  df <- se2^2 / ((v1 / n_case)^2 / (n_case - 1) + (v2 / n_ctrl)^2 / (n_ctrl - 1))
  pval <- 2 * pt(-abs(tstat), df)
  bad <- !is.finite(se2) | se2 <= 0 | !is.finite(tstat)
  tstat[bad] <- NA_real_; pval[bad] <- NA_real_
  data.frame(gene = rownames(wl), log2FC_r = m1 - m2, t_r = tstat, p_r = pval,
             stringsAsFactors = FALSE)
}

failures <- character(0)
cat("Welch's t-test: R re-implementation vs original Python/scipy output\n")
cat(strrep("=", 78), "\n", sep = "")

for (ACC in cohorts) {
  expr_path <- file.path("data/processed", paste0(ACC, "_expr.csv"))
  meta_path <- file.path("data/processed", paste0(ACC, "_meta.csv"))
  if (!file.exists(expr_path)) {
    failures <- c(failures, sprintf("%s: missing %s", ACC, expr_path)); next
  }
  mat <- read_expr(expr_path)
  meta <- read.csv(meta_path, check.names = FALSE, stringsAsFactors = FALSE)
  names(meta)[1] <- "sample_id"
  case_ids <- intersect(meta$sample_id[meta$diagnosis == "T2D"], colnames(mat))
  ctrl_ids <- intersect(meta$sample_id[meta$diagnosis == "Control"], colnames(mat))
  n_case <- length(case_ids); n_ctrl <- length(ctrl_ids)

  # --- the ORIGINAL pipeline's own preprocessing, step for step -------------
  e <- mat[, c(case_ids, ctrl_ids), drop = FALSE]
  e <- e[rowSums(e) > 0, , drop = FALSE]              # e.loc[(e.sum(axis=1) > 0)]
  if (!(ACC %in% ALREADY_NORMALISED)) e <- median_of_ratios(e)
  wl <- log2(e + 1)

  r_res <- welch(wl, n_case, n_ctrl)
  py <- py_all[py_all$cohort == ACC, c("gene", "log2FC", "pvalue", "t_stat")]
  names(py) <- c("gene", "log2FC_py", "p_py", "t_py")

  cmp <- merge(r_res, py, by = "gene")
  cmp <- cmp[is.finite(cmp$log2FC_r) & is.finite(cmp$log2FC_py) &
             is.finite(cmp$p_r) & is.finite(cmp$p_py), ]
  if (nrow(cmp) == 0L) {
    failures <- c(failures, sprintf("%s: no comparable genes after join", ACC)); next
  }

  d_lfc <- max(abs(cmp$logfc <- cmp$log2FC_r - cmp$log2FC_py))
  d_p   <- max(abs(cmp$p_r - cmp$p_py))
  r_lfc <- suppressWarnings(cor(cmp$log2FC_r, cmp$log2FC_py))
  r_p   <- suppressWarnings(cor(cmp$p_r, cmp$p_py))

  ok <- d_lfc < TOL_LFC && d_p < TOL_PVAL && r_lfc > MIN_CORR && r_p > MIN_CORR
  cat(sprintf("%-11s n_genes_compared=%6d  max|dlog2FC|=%.3e  max|dp|=%.3e  r_lfc=%.7f  r_p=%.7f  %s\n",
              ACC, nrow(cmp), d_lfc, d_p, r_lfc, r_p, if (ok) "PASS" else "FAIL"))
  if (!ok) {
    failures <- c(failures, sprintf("%s: max|dlog2FC|=%.3e max|dp|=%.3e r_lfc=%.7f r_p=%.7f",
                                    ACC, d_lfc, d_p, r_lfc, r_p))
  }
}

cat(strrep("=", 78), "\n", sep = "")
if (length(failures)) {
  cat("FAILED:\n"); for (f in failures) cat("  - ", f, "\n", sep = "")
  quit(status = 1L)
}
cat("All cohorts PASS: the R Welch's implementation agrees with the original\n")
cat("Python/scipy implementation to within ", TOL_LFC, " (log2FC) and ", TOL_PVAL, " (p).\n", sep = "")
quit(status = 0L)
