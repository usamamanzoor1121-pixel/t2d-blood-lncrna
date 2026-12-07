#!/usr/bin/env Rscript
# =============================================================================
# cross_cohort_transfer.R — Stage 5: does any signature transfer between cohorts?
# =============================================================================
# This addresses the central scientific question of the revision directly:
# "whether any gene signature demonstrates reproducible, statistically defensible
# discriminatory performance across independent cohorts."
#
# WHY THIS IS THE DECISIVE ANALYSIS, AND THE IN-SAMPLE H-SCORES ARE NOT.
# An in-sample H-score evaluates a signature on the very samples whose
# case/control contrast selected its genes. In a 5-vs-5 cohort that yields
# H = 1.000 almost by construction. Beating a matched-length random gene-set
# null in-sample is therefore expected and nearly uninformative about
# generalisation: the genes were chosen to maximise exactly that quantity. The
# in-sample scores are retained for their legitimate purpose - comparing DE
# methods on one scale, which is what review Phase 3.1 asks of them - and are
# never read as validation.
#
# A signature derived in cohort A and scored on cohort B's samples has no such
# circularity. That is independent evidence.
#
# COMMON GENE SPACE. Signatures are built from the intersection of all
# whole-blood cohorts' eligible gene universes. Two reasons:
#   1. A transferred signature must exist in the target cohort. Stage 3 showed
#      coverage is wildly uneven (median cohort coverage 3/8 for lncRNA vs 8/8
#      for protein-coding), so transferring an arbitrary top-N list would lose a
#      variable, biotype-correlated fraction of its genes and make every
#      comparison incommensurable.
#   2. With a fixed common space, signature length is preserved exactly on
#      transfer, so the matched-length random null is apples-to-apples in both
#      the source and the target.
# The restriction this imposes on the gene space - especially on lncRNA
# representation - is measured and reported rather than glossed.
#
# GSE185011 (PBMC) is never pooled with whole blood. The common space is built
# from whole-blood cohorts only; PBMC transfers are reported separately and
# labelled.
#
# Usage:
#   Rscript scripts/hobotnica/cross_cohort_transfer.R [--draws N] [--cores N]
#       [--out DIR] [--quick]
# =============================================================================

suppressWarnings(suppressMessages({
  library(Hobotnica)
  library(parallel)
}))
source("scripts/lib/cohort_io.R")
source("scripts/hobotnica/hobotnica_core.R")

args <- commandArgs(trailingOnly = TRUE)
getopt <- function(flag, default) {
  i <- which(args == flag)
  if (length(i) && length(args) > i[1]) args[i[1] + 1L] else default
}
N_DRAWS <- as.integer(getopt("--draws", "100000"))
N_CORES <- as.integer(getopt("--cores", "5"))
OUT <- getopt("--out", "results/revised/hobotnica")
MASTER_SEED <- as.integer(getopt("--seed", "20261111"))
if ("--quick" %in% args) N_DRAWS <- 200L

DE_DIR <- "results/revised/differential_expression"
LENGTHS <- c(50L, 100L, 200L, 500L)
ALPHA <- 0.05
# Primary metric is Euclidean on per-gene z-scored expression (pre-specified in
# docs/stage5_execution_plan.md). `--metric spearman` reruns the whole transfer
# analysis with 1 - Spearman correlation instead, as a sensitivity check on
# whether the central negative result depends on that choice. Outputs are
# suffixed by metric so the two never overwrite each other.
METRIC <- getopt("--metric", "euclidean")
if (!METRIC %in% c("euclidean", "spearman")) {
  stop("--metric must be 'euclidean' or 'spearman'", call. = FALSE)
}
SUFFIX <- if (METRIC == "euclidean") "" else paste0("__", METRIC)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

cat("Stage 5: cross-cohort signature transfer\n")
cat("  draws per null:", N_DRAWS, " cores:", N_CORES, " seed:", MASTER_SEED,
    " metric:", METRIC, "\n\n")

harm <- load_harmonisation_map()
ann <- read.csv(ANNOTATION_TABLE, stringsAsFactors = FALSE)
coarse_of <- setNames(ann$coarse_class, ann$gene_symbol)

# --- load every cohort once --------------------------------------------------
co <- list()
universes <- list()
for (acc in ALL_COHORTS) {
  cat("loading ", acc, " ... ", sep = "")
  # Same rationale as run_hobotnica.R: score on Stage 2's own gene universe.
  uni_stage2 <- stage2_gene_universe(acc, harm = harm)
  x <- load_cohort(acc, harm = harm, gene_subset = uni_stage2)
  x$X <- t(x$zmat)
  co[[acc]] <- x
  # Eligible universe: present in the matrix, non-zero variance, and actually
  # tested by DE in this cohort (any method - Stage 2 gave all methods in a
  # cohort the same gene universe by design).
  de_any <- list.files(DE_DIR, pattern = paste0("^", acc, "__.*__unadj\\.csv\\.gz$"),
                       full.names = TRUE)
  tested <- unique(unlist(lapply(de_any, function(f) {
    d <- read.csv(f, stringsAsFactors = FALSE)
    as.character(harmonise_names(d$gene, harm))
  })))
  universes[[acc]] <- setdiff(intersect(tested, colnames(x$X)), x$zero_variance_genes)
  cat(length(x$samples), " samples, ", length(universes[[acc]]),
      " eligible genes\n", sep = "")
}

# --- common gene space across WHOLE-BLOOD cohorts only -----------------------
common <- Reduce(intersect, universes[WHOLE_BLOOD_COHORTS])
cat("\ncommon whole-blood gene space: ", length(common), " genes\n", sep = "")
cls <- coarse_of[common]
comp <- table(ifelse(is.na(cls), "unannotated", cls))
for (nm in names(comp)) cat("  ", nm, ": ", comp[[nm]], "\n", sep = "")

# How much of each biotype survives the intersection? This is the honest measure
# of what cross-cohort evaluation can and cannot see.
union_all <- unique(unlist(universes[WHOLE_BLOOD_COHORTS]))
cls_u <- coarse_of[union_all]
space_rows <- do.call(rbind, lapply(
  unique(c(names(comp), unique(ifelse(is.na(cls_u), "unannotated", cls_u)))),
  function(k) {
    in_union <- sum(ifelse(is.na(cls_u), "unannotated", cls_u) == k)
    in_common <- sum(ifelse(is.na(cls), "unannotated", cls) == k)
    data.frame(coarse_class = k, n_in_union_of_cohorts = in_union,
               n_in_common_space = in_common,
               pct_retained = if (in_union > 0) 100 * in_common / in_union else NA_real_,
               stringsAsFactors = FALSE)
  }))
write.csv(space_rows, file.path(OUT, paste0("common_gene_space_composition", SUFFIX, ".csv")),
          row.names = FALSE)
cat("\nretention through the intersection, by biotype:\n")
print(space_rows, row.names = FALSE)

pbmc_common <- intersect(common, universes[[PBMC_COHORTS[1]]])
cat("\ngenes of the common space also present in ", PBMC_COHORTS[1], " (PBMC): ",
    length(pbmc_common), " of ", length(common), "\n", sep = "")

# --- build signatures in the common space ------------------------------------
sigs <- list()
for (acc in ALL_COHORTS) {
  de_files <- list.files(DE_DIR, pattern = paste0("^", acc, "__.*\\.csv\\.gz$"),
                         full.names = TRUE)
  for (f in de_files) {
    parts <- sub("\\.csv\\.gz$", "", sub(paste0("^", acc, "__"), "", basename(f)))
    sp <- strsplit(parts, "__")[[1]]
    if (length(sp) < 2L) next
    method <- sp[1]; model <- paste(sp[-1], collapse = "__")
    de <- read.csv(f, stringsAsFactors = FALSE)
    de$gene <- as.character(harmonise_names(de$gene, harm))
    de <- de[!duplicated(de$gene) & !is.na(de$pvalue), , drop = FALSE]
    # restrict to the common space BEFORE ranking, so a top-N list is the top N
    # of what can actually be transferred
    de <- de[de$gene %in% common, , drop = FALSE]
    de <- de[order(de$pvalue, -abs(de$log2FC), de$gene), , drop = FALSE]
    for (N in LENGTHS) {
      if (nrow(de) < N) next
      sigs[[length(sigs) + 1L]] <- list(
        source = acc, method = method, model = model, length = N,
        genes = de$gene[seq_len(N)])
    }
  }
}
cat("\nsignatures built in the common space: ", length(sigs), "\n", sep = "")

# --- matched-length random nulls, per target cohort, from the common space ----
null_cache <- list(); null_rows <- list()
for (tgt in ALL_COHORTS) {
  uni <- if (tgt %in% PBMC_COHORTS) pbmc_common else common
  for (N in LENGTHS) {
    key <- paste(tgt, N, sep = "|")
    sd_ <- derive_seed(MASTER_SEED, "xcohort", tgt, N, METRIC)
    t0 <- Sys.time()
    nv <- random_geneset_null(co[[tgt]]$X, uni, N, co[[tgt]]$labels, METRIC,
                              n_draws = N_DRAWS, seed = sd_, n_cores = N_CORES)
    null_cache[[key]] <- nv
    if (!length(nv)) next
    null_rows[[length(null_rows) + 1L]] <- data.frame(
      target_cohort = tgt, signature_length = N, universe = "common_space",
      universe_size = length(uni), n_draws = length(nv), seed = sd_,
      null_mean = mean(nv), null_sd = sd(nv),
      null_q95 = quantile(nv, .95, names = FALSE),
      null_q99 = quantile(nv, .99, names = FALSE),
      p_floor = 1 / (1 + length(nv)),
      seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")),
      stringsAsFactors = FALSE)
    cat("  null ", tgt, " L=", N, ": mean=", signif(mean(nv), 4),
        " q95=", signif(quantile(nv, .95, names = FALSE), 4), "\n", sep = "")
  }
}
write.csv(do.call(rbind, null_rows),
          file.path(OUT, paste0("cross_cohort_nulls", SUFFIX, ".csv")), row.names = FALSE)

# --- evaluate every signature in every cohort --------------------------------
rows <- list()
for (s in sigs) {
  for (tgt in ALL_COHORTS) {
    X <- co[[tgt]]$X
    present <- intersect(s$genes, colnames(X))
    if (tgt %in% PBMC_COHORTS) {
      # PBMC genes are a subset of the common space; record the shortfall rather
      # than silently scoring a shorter signature against an N-length null.
      if (length(present) < s$length) {
        rows[[length(rows) + 1L]] <- data.frame(
          source_cohort = s$source, target_cohort = tgt,
          same_cohort = FALSE, target_tissue = co[[tgt]]$tissue,
          method = s$method, model = s$model, signature_length = s$length,
          n_genes_present = length(present),
          h_score = NA_real_, p_empirical = NA_real_,
          null_mean = NA_real_, z_vs_null = NA_real_,
          note = sprintf("skipped: only %d of %d signature genes present in PBMC cohort",
                         length(present), s$length),
          stringsAsFactors = FALSE)
          next
      }
    }
    h <- h_score(X, present, co[[tgt]]$labels, METRIC)
    nv <- null_cache[[paste(tgt, s$length, sep = "|")]]
    p <- if (length(nv)) empirical_p(h, nv) else NA_real_
    rows[[length(rows) + 1L]] <- data.frame(
      source_cohort = s$source, target_cohort = tgt,
      same_cohort = identical(s$source, tgt),
      target_tissue = co[[tgt]]$tissue,
      method = s$method, model = s$model, signature_length = s$length,
      n_genes_present = length(present),
      h_score = h, p_empirical = p,
      null_mean = if (length(nv)) mean(nv) else NA_real_,
      z_vs_null = if (length(nv) && sd(nv) > 0) (h - mean(nv)) / sd(nv) else NA_real_,
      note = "", stringsAsFactors = FALSE)
  }
}
tr <- do.call(rbind, rows)

# --- BH correction within target cohort (the testing family) -----------------
tr$padj_within_target <- NA_real_
for (tgt in unique(tr$target_cohort)) {
  i <- which(tr$target_cohort == tgt & !tr$same_cohort & !is.na(tr$p_empirical))
  if (length(i)) tr$padj_within_target[i] <- p.adjust(tr$p_empirical[i], method = "BH")
}
write.csv(tr, file.path(OUT, paste0("cross_cohort_transfer", SUFFIX, ".csv")), row.names = FALSE)

# --- summary -----------------------------------------------------------------
cat("\n", strrep("=", 92), "\n", sep = "")
cat("IN-SAMPLE vs TRANSFERRED H-SCORES (whole-blood cohorts, unadjusted model)\n")
cat(strrep("=", 92), "\n", sep = "")
wb <- tr[tr$target_tissue == "whole_blood" & tr$model == "unadj" &
         tr$source_cohort %in% WHOLE_BLOOD_COHORTS, ]
ins <- wb[wb$same_cohort, ]
out <- wb[!wb$same_cohort, ]
cat(sprintf("in-sample  : n=%d, mean H=%.4f, median=%.4f, range [%.4f, %.4f]\n",
            nrow(ins), mean(ins$h_score), median(ins$h_score),
            min(ins$h_score), max(ins$h_score)))
cat(sprintf("transferred: n=%d, mean H=%.4f, median=%.4f, range [%.4f, %.4f]\n",
            nrow(out), mean(out$h_score), median(out$h_score),
            min(out$h_score), max(out$h_score)))
cat(sprintf("transferred: mean of matched null = %.4f; mean (H - null) = %+.4f\n",
            mean(out$null_mean), mean(out$h_score - out$null_mean)))
n_sig <- sum(out$padj_within_target < ALPHA, na.rm = TRUE)
cat(sprintf("\ntransferred signatures with BH-adjusted empirical p < %.2f: %d of %d (%.1f%%)\n",
            ALPHA, n_sig, nrow(out), 100 * n_sig / nrow(out)))
if (n_sig > 0) {
  best <- out[order(out$padj_within_target, -out$h_score), ][seq_len(min(15, n_sig)), ]
  cat("\nthe transferred signatures that do reach significance:\n")
  print(best[, c("source_cohort", "target_cohort", "method", "signature_length",
                 "h_score", "null_mean", "z_vs_null", "p_empirical",
                 "padj_within_target")], row.names = FALSE)
}
cat("\nby source cohort (transferred only, mean over targets):\n")
agg <- aggregate(cbind(h_score, null_mean, z_vs_null) ~ source_cohort, data = out, FUN = mean)
agg$n_sig <- vapply(agg$source_cohort, function(a)
  sum(out$padj_within_target[out$source_cohort == a] < ALPHA, na.rm = TRUE), integer(1))
agg$n_tests <- vapply(agg$source_cohort, function(a)
  sum(out$source_cohort == a), integer(1))
print(agg, row.names = FALSE)
cat("\nby method (transferred only):\n")
aggm <- aggregate(cbind(h_score, z_vs_null) ~ method, data = out, FUN = mean)
aggm$n_sig <- vapply(aggm$method, function(m)
  sum(out$padj_within_target[out$method == m] < ALPHA, na.rm = TRUE), integer(1))
aggm$n_tests <- vapply(aggm$method, function(m) sum(out$method == m), integer(1))
print(aggm, row.names = FALSE)

cat("\nwrote ", file.path(OUT, paste0("cross_cohort_transfer", SUFFIX, ".csv")), "\n", sep = "")
cat("wrote ", file.path(OUT, paste0("cross_cohort_nulls", SUFFIX, ".csv")), "\n", sep = "")
cat("wrote ", file.path(OUT, paste0("common_gene_space_composition", SUFFIX, ".csv")), "\n", sep = "")
