#!/usr/bin/env Rscript
# =============================================================================
# run_de_methods.R — per-cohort differential expression by four methods
# =============================================================================
# Addresses Issue 2 of the Medvedeva review ("single differential-expression
# method"). Runs, for ONE cohort, every DE method that is *validly applicable*
# to that cohort's actual data type:
#
#   DESeq2        — negative-binomial GLM, Wald test        (integer counts only)
#   edgeR         — NB GLM + quasi-likelihood F-test (TMM)  (integer counts only)
#   limma-voom    — voom precision weights + empirical Bayes (integer counts only)
#   limma-trend   — empirical Bayes on log2 values          (already-normalised data)
#   Welch's t-test— the original study's method, re-run here (all cohorts)
#
# Design principles (deliberate, and disclosed in the methods documentation):
#  * SAME sample set for every method within a cohort (Issue 2: "use consistent
#    sample sets wherever method assumptions permit").
#  * SAME gene universe for every method within a cohort, so that cross-method
#    comparisons and BH-FDR are computed over identical gene sets. The universe
#    comes from edgeR::filterByExpr for count data, or an explicit
#    expressed-in-at-least-min(group n)-samples rule for already-normalised data.
#  * Methods are NEVER forced onto inappropriate input (Issue 2: "do not force
#    all methods to use inappropriate input data merely to achieve superficial
#    comparability"). A cohort without raw counts gets no DESeq2/edgeR/voom run,
#    and the reason is recorded in the run manifest rather than silently omitted.
#  * Every output row carries its own method, normalisation, model formula,
#    software version and gene-filter rule, so provenance never has to be
#    reconstructed later.
#
# Usage:
#   Rscript scripts/differential_expression/run_de_methods.R <ACCESSION> [outdir]
#
# Inputs : data/processed/<ACC>_expr.csv, data/processed/<ACC>_meta.csv
# Outputs: <outdir>/<ACC>__<method>.csv  (one tidy table per method)
#          <outdir>/<ACC>__manifest.json (run provenance, incl. skipped methods)
# =============================================================================

suppressWarnings(suppressMessages({
  library(methods)
}))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop(paste("usage: run_de_methods.R <ACCESSION> [outdir]",
             "[covariate_csv] [covariate_names_comma_separated]"), call. = FALSE)
}
ACC <- args[1]
OUTDIR <- if (length(args) >= 2L) args[2] else "results/revised/differential_expression"
COVAR_CSV <- if (length(args) >= 3L && nzchar(args[3])) args[3] else NA_character_
COVAR_NAMES <- if (length(args) >= 4L && nzchar(args[4]))
  trimws(strsplit(args[4], ",")[[1]]) else character(0)
ADJUSTED <- length(COVAR_NAMES) > 0L
# Output tag keeps adjusted and unadjusted runs side by side rather than
# overwriting, so the review's required before/after comparison (Phase 2.4) is a
# file diff rather than a re-run.
MODEL_TAG <- if (ADJUSTED) paste0("adj-", paste(COVAR_NAMES, collapse = "+")) else "unadj"
# Appended to every recorded model_formula string so provenance always states the
# formula that was actually fitted, not a template.
COV_SUFFIX <- if (ADJUSTED) paste0(" + ", paste(COVAR_NAMES, collapse = " + ")) else ""
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

# --- cohort data-type registry -----------------------------------------------
# Derived from docs/data_quality_report.md §4-§6, which was itself produced by
# direct inspection of each cohort's raw file (not from the manuscript's prose).
#   raw_counts        : integer counts straight from the GEO supplementary file
#   estimated_counts  : fractional expected counts (RSEM/Salmon-style) -> rounded
#                       to integers for the count-based methods, disclosed
#   normalised        : FPKM or pre-normalised counts; count-based NB methods are
#                       NOT valid, limma-trend on log2 is
DATA_TYPE <- c(
  GSE221521 = "raw_counts",
  GSE280402 = "estimated_counts",
  GSE154881 = "raw_counts",
  GSE153315 = "raw_counts",
  GSE185011 = "normalised",
  GSE184050 = "normalised",
  GSE181143 = "raw_counts",
  GSE114192 = "raw_counts"
)
if (!ACC %in% names(DATA_TYPE)) {
  stop(sprintf("unknown cohort '%s' (expected one of: %s)",
               ACC, paste(names(DATA_TYPE), collapse = ", ")), call. = FALSE)
}
dtype <- DATA_TYPE[[ACC]]
count_like <- dtype %in% c("raw_counts", "estimated_counts")

msg <- function(...) cat(sprintf("[%s] ", ACC), ..., "\n", sep = "")

# Count-based methods need integer counts. For the one cohort whose GEO file
# holds fractional expected counts (GSE280402 — see docs/data_quality_report.md
# §5) they are rounded first: the standard, disclosed way to feed RSEM/Salmon-
# style expected counts to an NB model, rather than silently passing fractional
# values in or silently dropping the cohort.
integer_counts <- function(m) {
  r <- round(m)
  if (max(r, na.rm = TRUE) > .Machine$integer.max) {
    stop("a count value exceeds R's integer range — refusing to coerce", call. = FALSE)
  }
  storage.mode(r) <- "integer"
  r
}

# --- load expression + metadata ----------------------------------------------
expr_path <- file.path("data/processed", paste0(ACC, "_expr.csv"))
meta_path <- file.path("data/processed", paste0(ACC, "_meta.csv"))
for (p in c(expr_path, meta_path)) {
  if (!file.exists(p)) stop(sprintf("missing input: %s", p), call. = FALSE)
}

# Read the header explicitly rather than letting read.csv infer it. Several of
# these CSVs were written by pandas with an unnamed index column, so their header
# line has one FEWER field than the data rows — which silently triggers
# read.table()'s "use the first column as row names" heuristic and would shift
# the first sample into the gene-ID position. Naming the first column up front
# makes the parse deterministic for all 8 cohorts regardless of index naming.
# check.names=FALSE then keeps sample IDs verbatim so they join to the metadata
# without R's make.names() mangling them.
hdr <- strsplit(readLines(expr_path, n = 1L), ",")[[1]]
hdr <- gsub('^"|"$', "", hdr)
if (!nzchar(hdr[1])) hdr[1] <- "gene_id"
raw <- read.csv(expr_path, header = FALSE, skip = 1L, col.names = hdr,
                check.names = FALSE, stringsAsFactors = FALSE)
genes <- as.character(raw[[1]])
mat <- as.matrix(raw[, -1, drop = FALSE])
storage.mode(mat) <- "double"
rownames(mat) <- genes
if (anyNA(mat)) {
  stop(sprintf("%d non-numeric/NA cell(s) after parsing %s — refusing to proceed with a silently corrupted matrix",
               sum(is.na(mat)), expr_path), call. = FALSE)
}

# Collapse duplicate gene symbols by summing, mirroring exactly what the
# original pipeline does (02_meta_analysis_deg.py::load_cohort uses
# expr.groupby(expr.index).sum()). GSE153315 and GSE185011 each carry 2
# duplicate rows; every other cohort has none.
n_dup <- sum(duplicated(genes))
if (n_dup > 0L) {
  msg("collapsing ", n_dup, " duplicate gene row(s) by sum")
  mat <- rowsum(mat, group = rownames(mat), reorder = FALSE)
}
mat <- mat[!is.na(rownames(mat)) & rownames(mat) != "", , drop = FALSE]

meta <- read.csv(meta_path, check.names = FALSE, stringsAsFactors = FALSE)
names(meta)[1] <- "sample_id"
rownames(meta) <- meta$sample_id

shared <- intersect(colnames(mat), meta$sample_id)
if (length(shared) == 0L) stop("no overlapping sample IDs between expr and meta", call. = FALSE)
meta <- meta[shared, , drop = FALSE]
case_ids <- meta$sample_id[meta$diagnosis == "T2D"]
ctrl_ids <- meta$sample_id[meta$diagnosis == "Control"]
samples <- c(case_ids, ctrl_ids)
mat <- mat[, samples, drop = FALSE]
cond <- factor(c(rep("T2D", length(case_ids)), rep("Control", length(ctrl_ids))),
               levels = c("Control", "T2D"))   # Control is the reference level
n_case <- length(case_ids); n_ctrl <- length(ctrl_ids)
msg("loaded ", nrow(mat), " genes x ", ncol(mat), " samples (T2D=", n_case,
    ", Control=", n_ctrl, "), data type: ", dtype)

MIN_GROUP_N <- 4L   # same floor the original pipeline used (MIN_GROUP_N = 4)
if (n_case < MIN_GROUP_N || n_ctrl < MIN_GROUP_N) {
  stop(sprintf("too few samples per arm (T2D=%d, Control=%d; floor=%d)",
               n_case, n_ctrl, MIN_GROUP_N), call. = FALSE)
}

# --- optional covariate adjustment -------------------------------------------
# Covariates enter the DESIGN MATRIX. Expression is never pre-residualised: the
# review explicitly forbids `removeBatchEffect` before formal testing (Phase 1.3),
# because pre-adjusting the data and then testing it understates residual variance.
covar_df <- NULL
if (ADJUSTED) {
  if (is.na(COVAR_CSV) || !file.exists(COVAR_CSV)) {
    stop(sprintf("covariate names given (%s) but no readable covariate file at %s",
                 paste(COVAR_NAMES, collapse = ","), COVAR_CSV), call. = FALSE)
  }
  cv <- read.csv(COVAR_CSV, check.names = FALSE, stringsAsFactors = FALSE)
  if (!"sample_id" %in% names(cv)) {
    stop("covariate file must have a 'sample_id' column", call. = FALSE)
  }
  if ("cohort" %in% names(cv)) cv <- cv[cv$cohort == ACC, , drop = FALSE]
  missing_cols <- setdiff(COVAR_NAMES, names(cv))
  if (length(missing_cols)) {
    stop(sprintf("covariate column(s) absent from %s: %s",
                 COVAR_CSV, paste(missing_cols, collapse = ", ")), call. = FALSE)
  }
  cv <- cv[!duplicated(cv$sample_id), , drop = FALSE]
  rownames(cv) <- cv$sample_id
  have <- intersect(samples, cv$sample_id)
  sub <- cv[have, COVAR_NAMES, drop = FALSE]
  complete <- have[stats::complete.cases(sub)]
  n_dropped <- length(samples) - length(complete)
  if (n_dropped > 0L) {
    msg("covariate adjustment drops ", n_dropped, " sample(s) with missing ",
        paste(COVAR_NAMES, collapse = "/"), " value(s)")
  }
  case_ids <- intersect(case_ids, complete)
  ctrl_ids <- intersect(ctrl_ids, complete)
  samples <- c(case_ids, ctrl_ids)
  n_case <- length(case_ids); n_ctrl <- length(ctrl_ids)
  if (n_case < MIN_GROUP_N || n_ctrl < MIN_GROUP_N) {
    stop(sprintf(paste("after dropping incomplete covariate rows, too few samples per",
                       "arm (T2D=%d, Control=%d; floor=%d): this cohort cannot support",
                       "a %s-adjusted model"),
                 n_case, n_ctrl, MIN_GROUP_N, paste(COVAR_NAMES, collapse = "+")),
         call. = FALSE)
  }
  mat <- mat[, samples, drop = FALSE]
  cond <- factor(c(rep("T2D", n_case), rep("Control", n_ctrl)),
                 levels = c("Control", "T2D"))
  covar_df <- cv[samples, COVAR_NAMES, drop = FALSE]
  for (cn in COVAR_NAMES) {
    if (is.character(covar_df[[cn]])) {
      covar_df[[cn]] <- factor(covar_df[[cn]])
    } else if (is.numeric(covar_df[[cn]])) {
      # Centred and scaled on DESeq2's own advice: it warns that numeric
      # covariates with mean or SD above ~5 (e.g. age in years) can induce
      # collinearity with the intercept and impair GLM convergence. Centring
      # changes neither the condition coefficient's interpretation nor its test.
      covar_df[[cn]] <- as.numeric(scale(covar_df[[cn]]))
    }
  }
  # Refuse an unidentifiable or near-saturated model rather than returning
  # confident-looking nonsense from it.
  n_param <- 2L + sum(vapply(COVAR_NAMES, function(cn) {
    x <- covar_df[[cn]]
    if (is.factor(x)) max(nlevels(x) - 1L, 0L) else 1L
  }, integer(1)))
  resid_df <- length(samples) - n_param
  msg("adjusted model: ~condition + ", paste(COVAR_NAMES, collapse = " + "),
      " | n=", length(samples), ", parameters=", n_param, ", residual df=", resid_df)
  if (resid_df < 3L) {
    stop(sprintf(paste("adjusted model leaves only %d residual degrees of freedom",
                       "(n=%d, parameters=%d): refusing to fit an unstable model"),
                 resid_df, length(samples), n_param), call. = FALSE)
  }
  for (cn in COVAR_NAMES) {
    x <- covar_df[[cn]]
    if (is.factor(x) && any(table(x, cond) == 0L)) {
      stop(sprintf(paste("covariate '%s' is confounded with condition in this cohort",
                         "(empty cell in the %s x condition table): the adjusted model",
                         "is not identifiable"), cn, cn), call. = FALSE)
    }
  }
}

# --- shared gene universe ----------------------------------------------------
# One filter per cohort, applied identically to all methods run on that cohort.
if (ADJUSTED) {
  design <- model.matrix(stats::as.formula(
    paste0("~cond + ", paste(COVAR_NAMES, collapse = " + "))),
    data = cbind(covar_df, cond = cond))
  colnames(design)[1:2] <- c("Intercept", "condT2D")
} else {
  design <- model.matrix(~cond)
  colnames(design) <- c("Intercept", "condT2D")
}

if (count_like) {
  if (!requireNamespace("edgeR", quietly = TRUE)) {
    stop("edgeR is required to define the shared count gene universe but is not installed", call. = FALSE)
  }
  counts_int <- integer_counts(mat)
  dge_all <- edgeR::DGEList(counts = counts_int, group = cond)
  # Deliberately filtered against the UNADJUSTED design even in an adjusted run.
  # filterByExpr's threshold depends on the design matrix, so filtering against
  # the adjusted design would give the adjusted run a different gene universe
  # (observed: 22,677 vs 18,437 genes for GSE153315) and the before/after
  # comparison the review asks for (Phase 2.4) would no longer be like-for-like.
  filter_design <- model.matrix(~cond)
  colnames(filter_design) <- c("Intercept", "condT2D")
  keep <- edgeR::filterByExpr(dge_all, design = filter_design)
  gene_filter <- "edgeR::filterByExpr(design = ~condition), default parameters (unadjusted design used even in adjusted runs, so the gene universe is identical across models)"
} else {
  # Already-normalised data: no count-based filter is meaningful. Require a gene
  # to be non-zero in at least as many samples as the smaller group, which is the
  # most permissive rule that still removes all-but-a-handful-of-samples dropouts.
  min_n <- min(n_case, n_ctrl)
  keep <- rowSums(mat > 0) >= min_n
  gene_filter <- sprintf("non-zero in >= min(n_case, n_ctrl) = %d samples", min_n)
}
msg("gene universe: ", sum(keep), " of ", nrow(mat), " genes retained [", gene_filter, "]")
mat <- mat[keep, , drop = FALSE]
n_genes_tested <- nrow(mat)

results_list <- list()
skipped <- list()
timings <- list()
provenance <- list()   # per-method provenance -> manifest (NOT repeated per row)

# Per-gene tables carry only per-gene facts. Everything constant within a run
# (normalisation, model formula, software version, gene filter, group sizes) goes
# into the run manifest exactly once. Repeating those strings on every one of
# ~17,000 rows inflated the first version of these outputs to 146 MB across the
# 8 cohorts, for zero added information.
tidy_out <- function(gene, log2FC, stat, pvalue, padj, method,
                     normalization, model_formula, software_version) {
  provenance[[method]] <<- list(
    normalization = normalization,
    model_formula = model_formula,
    software_version = software_version
  )
  data.frame(
    gene = gene, log2FC = log2FC, stat = stat, pvalue = pvalue, padj = padj,
    method = method, cohort = ACC,
    stringsAsFactors = FALSE
  )
}

# --- method 1: DESeq2 --------------------------------------------------------
if (count_like) {
  if (requireNamespace("DESeq2", quietly = TRUE)) {
    t0 <- Sys.time()
    counts_int <- integer_counts(mat)
    coldata <- data.frame(condition = cond, row.names = colnames(counts_int))
    dds_formula <- ~condition
    if (ADJUSTED) {
      coldata <- cbind(coldata, covar_df[colnames(counts_int), , drop = FALSE])
      dds_formula <- stats::as.formula(
        paste0("~condition + ", paste(COVAR_NAMES, collapse = " + ")))
    }
    dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts_int,
                                          colData = coldata,
                                          design = dds_formula)
    dds <- DESeq2::DESeq(dds, quiet = TRUE)
    res <- DESeq2::results(dds, contrast = c("condition", "T2D", "Control"))
    # DESeq2's own defaults are kept deliberately: median-of-ratios size factors,
    # Cook's-distance outlier replacement, and independent filtering (which
    # legitimately sets padj = NA for low-information genes rather than inventing
    # a value for them).
    results_list$DESeq2 <- tidy_out(
      gene = rownames(res), log2FC = res$log2FoldChange, stat = res$stat,
      pvalue = res$pvalue, padj = res$padj, method = "DESeq2",
      normalization = "DESeq2 median-of-ratios size factors (internal)",
      model_formula = paste0("~condition", COV_SUFFIX, " (Control reference); Wald test, independent filtering on, Cook's outlier handling on"),
      software_version = as.character(utils::packageVersion("DESeq2"))
    )
    timings$DESeq2 <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    msg("DESeq2 done (", round(timings$DESeq2, 1), "s)")
  } else {
    skipped$DESeq2 <- "DESeq2 package not installed"
  }
} else {
  skipped$DESeq2 <- paste0("not valid for data_type='", dtype,
                           "': DESeq2's negative-binomial model requires raw integer counts, ",
                           "which were never deposited/retained for this cohort")
}

# --- method 2: edgeR (quasi-likelihood F-test) -------------------------------
if (count_like) {
  if (requireNamespace("edgeR", quietly = TRUE)) {
    t0 <- Sys.time()
    counts_int <- integer_counts(mat)
    dge <- edgeR::DGEList(counts = counts_int, group = cond)
    dge <- edgeR::calcNormFactors(dge)                 # TMM
    dge <- edgeR::estimateDisp(dge, design)
    fit <- edgeR::glmQLFit(dge, design)
    qlf <- edgeR::glmQLFTest(fit, coef = "condT2D")
    tt <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
    results_list$edgeR <- tidy_out(
      gene = rownames(tt), log2FC = tt$logFC, stat = tt$F,
      pvalue = tt$PValue, padj = tt$FDR, method = "edgeR",
      normalization = "TMM (edgeR::calcNormFactors)",
      model_formula = paste0("~condition", COV_SUFFIX, " (Control reference); glmQLFit + glmQLFTest (quasi-likelihood F-test)"),
      software_version = as.character(utils::packageVersion("edgeR"))
    )
    timings$edgeR <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    msg("edgeR done (", round(timings$edgeR, 1), "s)")
  } else {
    skipped$edgeR <- "edgeR package not installed"
  }
} else {
  skipped$edgeR <- paste0("not valid for data_type='", dtype,
                          "': edgeR's negative-binomial model requires raw integer counts")
}

# --- method 3: limma-voom (counts) or limma-trend (already-normalised) -------
if (requireNamespace("limma", quietly = TRUE)) {
  t0 <- Sys.time()
  if (count_like) {
    if (!requireNamespace("edgeR", quietly = TRUE)) {
      skipped$limma_voom <- "edgeR (needed for TMM normalisation before voom) not installed"
    } else {
      counts_int <- integer_counts(mat)
      dge <- edgeR::DGEList(counts = counts_int, group = cond)
      dge <- edgeR::calcNormFactors(dge)
      v <- limma::voom(dge, design)
      fit <- limma::eBayes(limma::lmFit(v, design))
      tt <- limma::topTable(fit, coef = "condT2D", number = Inf, sort.by = "none")
      results_list$limma_voom <- tidy_out(
        gene = rownames(tt), log2FC = tt$logFC, stat = tt$t,
        pvalue = tt$P.Value, padj = tt$adj.P.Val, method = "limma_voom",
        normalization = "TMM + voom precision weights",
        model_formula = paste0("~condition", COV_SUFFIX, " (Control reference); lmFit + eBayes on voom-transformed counts"),
        software_version = as.character(utils::packageVersion("limma"))
      )
      timings$limma_voom <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      msg("limma-voom done (", round(timings$limma_voom, 1), "s)")
      skipped$limma_trend <- "not applicable: this cohort has counts, so limma-voom was used instead"
    }
  } else {
    # limma-trend is limma's own documented route for log-expression input
    # (FPKM / pre-normalised counts), where voom's count-based mean-variance
    # model does not apply.
    log_mat <- log2(mat + 1)
    fit <- limma::eBayes(limma::lmFit(log_mat, design), trend = TRUE)
    tt <- limma::topTable(fit, coef = "condT2D", number = Inf, sort.by = "none")
    results_list$limma_trend <- tidy_out(
      gene = rownames(tt), log2FC = tt$logFC, stat = tt$t,
      pvalue = tt$P.Value, padj = tt$adj.P.Val, method = "limma_trend",
      normalization = "none applied here (input already FPKM/normalised); log2(x+1)",
      model_formula = paste0("~condition", COV_SUFFIX, " (Control reference); lmFit + eBayes(trend=TRUE) on log2 values"),
      software_version = as.character(utils::packageVersion("limma"))
    )
    timings$limma_trend <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    msg("limma-trend done (", round(timings$limma_trend, 1), "s)")
    skipped$limma_voom <- paste0("not valid for data_type='", dtype,
                                 "': voom's mean-variance model requires counts; limma-trend on log2 values used instead")
  }
} else {
  skipped$limma_voom <- "limma package not installed"
  skipped$limma_trend <- "limma package not installed"
}

# --- method 4: Welch's t-test (the original study's method) -------------------
# Re-implemented here so that it runs on exactly the same sample set and gene
# universe as the other three methods. The original Python implementation
# (02_meta_analysis_deg.py) stays untouched, and its output is used as an
# independent cross-check of this implementation (see tests/).
#
# Welch's t-test is a two-sample test with no covariate-adjusted form, so it is
# NOT run in an adjusted model. The adjusted linear-model equivalent is exactly
# what limma-voom / limma-trend provide, and the reason is recorded in the
# manifest rather than the method silently disappearing from adjusted output.
if (!ADJUSTED) {
t0 <- Sys.time()
row_vars <- function(x) {
  # unbiased (n-1) row variances without requiring matrixStats
  n <- ncol(x); m <- rowMeans(x)
  rowSums((x - m)^2) / (n - 1)
}
median_of_ratios <- function(counts) {
  # DESeq2-style size factors, matching 02_meta_analysis_deg.py's own
  # median_of_ratios_normalise(): geometric mean per gene over non-zero values,
  # then the median per-sample ratio.
  lc <- log(counts)
  lc[!is.finite(lc)] <- NA
  gm <- rowMeans(lc, na.rm = TRUE)
  ok <- is.finite(gm)
  ratios <- sweep(lc[ok, , drop = FALSE], 1, gm[ok], "-")
  sf <- exp(apply(ratios, 2, median, na.rm = TRUE))
  sf[!is.finite(sf) | sf == 0] <- 1
  sweep(counts, 2, sf, "/")
}

welch_input <- if (count_like) median_of_ratios(mat) else mat
wl <- log2(welch_input + 1)
x_case <- wl[, seq_len(n_case), drop = FALSE]
x_ctrl <- wl[, n_case + seq_len(n_ctrl), drop = FALSE]
m1 <- rowMeans(x_case); m2 <- rowMeans(x_ctrl)
v1 <- row_vars(x_case);  v2 <- row_vars(x_ctrl)
se2 <- v1 / n_case + v2 / n_ctrl
tstat <- (m1 - m2) / sqrt(se2)
df <- se2^2 / ((v1 / n_case)^2 / (n_case - 1) + (v2 / n_ctrl)^2 / (n_ctrl - 1))
pval <- 2 * pt(-abs(tstat), df)
# Genes with no variance in either group yield an undefined t — reported as NA
# rather than silently dropped or given a fabricated p-value. (The original
# Python implementation skipped these rows entirely; here they are retained in
# the table with NA so the gene universe stays identical across methods.)
bad <- !is.finite(se2) | se2 <= 0 | !is.finite(tstat)
tstat[bad] <- NA_real_; pval[bad] <- NA_real_
padj <- p.adjust(pval, method = "BH")
results_list$welch_t <- tidy_out(
  gene = rownames(wl), log2FC = m1 - m2, stat = tstat, pvalue = pval, padj = padj,
  method = "welch_t",
  normalization = if (count_like) "median-of-ratios size factors, then log2(x+1)" else "none applied here (input already normalised); log2(x+1)",
  model_formula = "two-sample Welch (unequal-variance) t-test on log2 values; BH-FDR",
  software_version = paste0("R ", getRversion(), " (stats::pt)")
)
timings$welch_t <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
msg("Welch's t-test done (", round(timings$welch_t, 1), "s)")
} else {
  skipped$welch_t <- paste("not run in an adjusted model: Welch's two-sample",
                           "t-test has no covariate-adjusted form; limma provides",
                           "the adjusted linear-model equivalent")
}

# --- write outputs -----------------------------------------------------------
# Gzipped so the full per-gene evidence base can live in version control: the
# uncompressed tables are ~95% redundant (sorted gene symbols + repeated method
# and cohort labels) and compress by roughly an order of magnitude. Both R
# (read.csv) and pandas (read_csv) open .csv.gz transparently.
for (m in names(results_list)) {
  out <- file.path(OUTDIR, sprintf("%s__%s__%s.csv.gz", ACC, m, MODEL_TAG))
  con <- gzfile(out, "wt")
  write.csv(results_list[[m]], con, row.names = FALSE)
  close(con)
  msg("wrote ", out, " (", nrow(results_list[[m]]), " rows)")
}

json_escape <- function(s) gsub('"', '\\\\"', s)
method_block <- function(m) {
  pv <- provenance[[m]]
  sprintf(paste0('    "%s": {"seconds": %.2f, "normalization": "%s", ',
                 '"model_formula": "%s", "software_version": "%s"}'),
          m, timings[[m]],
          json_escape(if (is.null(pv)) "" else pv$normalization),
          json_escape(if (is.null(pv)) "" else pv$model_formula),
          json_escape(if (is.null(pv)) "" else pv$software_version))
}
manifest_lines <- c(
  "{",
  sprintf('  "cohort": "%s",', ACC),
  sprintf('  "data_type": "%s",', dtype),
  sprintf('  "n_case": %d,', n_case),
  sprintf('  "n_ctrl": %d,', n_ctrl),
  sprintf('  "n_genes_input": %d,', length(keep)),
  sprintf('  "n_genes_tested": %d,', n_genes_tested),
  sprintf('  "gene_filter": "%s",', json_escape(gene_filter)),
  sprintf('  "model_tag": "%s",', MODEL_TAG),
  sprintf('  "adjusted": %s,', if (ADJUSTED) "true" else "false"),
  sprintf('  "covariates": [%s],',
          if (ADJUSTED) paste0('"', paste(COVAR_NAMES, collapse = '", "'), '"') else ""),
  sprintf('  "r_version": "%s",', getRversion()),
  sprintf('  "run_timestamp_utc": "%s",', format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")),
  '  "methods_run": {',
  paste0(vapply(names(timings), method_block, character(1)), collapse = ",\n"),
  "  },",
  '  "methods_skipped": {',
  if (length(skipped)) paste0(sprintf('    "%s": "%s"', names(skipped), json_escape(unlist(skipped))),
                               collapse = ",\n") else "",
  "  }",
  "}"
)
writeLines(manifest_lines, file.path(OUTDIR, sprintf("%s__manifest__%s.json", ACC, MODEL_TAG)))
msg("wrote manifest; methods run: ", paste(names(results_list), collapse = ", "),
    if (length(skipped)) paste0("; skipped: ", paste(names(skipped), collapse = ", ")) else "")
