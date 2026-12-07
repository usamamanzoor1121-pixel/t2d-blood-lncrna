# =============================================================================
# scripts/hobotnica/hobotnica_core.R
# =============================================================================
# Scoring and empirical-null machinery around the published Hobotnica package.
#
# The H-score itself is ALWAYS computed by `Hobotnica::Hobotnica()`, the
# unmodified published function. Nothing here reimplements it. What is
# implemented locally is signature extraction, the two empirical nulls, and the
# p-value calculus, for three reasons the reference helpers cannot satisfy:
#
#   1. The package's `GenerateRandomSignatures()` forks a cluster and samples
#      inside the workers, so its output depends on core count and cannot be
#      reproduced exactly. Here every random draw is generated single-threaded
#      from a deterministic seed and only the (deterministic) scoring is
#      parallelised, so results are bit-identical for any number of cores.
#   2. A matched-length random gene set does not depend on which DE method
#      produced the observed signature, so one null can be shared across all
#      methods for a given (cohort, length, metric). The reference helper has no
#      way to express that, and recomputing it per method would cost 4-5x for
#      identical numbers.
#   3. The package's own p-value helper (`Hobot_pval`, unexported) returns
#      `mean(null <= observed)` - the complement of a p-value - and has no
#      finite-sample correction. Reporting a permutation p-value of exactly 0 is
#      forbidden here, so the corrected form is used.
#
# CALIBRATION, established empirically in tests/test_hobotnica_reference.R:
# a chance-level H-score on this implementation is ~0.501, NOT 0. H is therefore
# only ever interpreted against its own matched empirical null, and only within a
# cohort (H depends on group sizes through the within-class pair count).
# =============================================================================

suppressWarnings(suppressMessages({
  library(Hobotnica)
  library(parallel)
}))

#' Sample-by-sample distance for one signature.
#'
#' @param X samples x genes matrix (rows are samples).
#' @param genes character vector of gene names, all present in colnames(X).
#' @param metric "euclidean" or "spearman".
signature_distance <- function(X, genes, metric = "euclidean") {
  sub <- X[, genes, drop = FALSE]
  if (metric == "euclidean") {
    stats::dist(sub)
  } else if (metric == "spearman") {
    cc <- suppressWarnings(stats::cor(t(sub), method = "spearman"))
    cc[!is.finite(cc)] <- 0
    stats::as.dist(1 - cc)
  } else {
    stop("unknown metric: ", metric, call. = FALSE)
  }
}


#' H-score for one signature.
h_score <- function(X, genes, labels, metric = "euclidean") {
  Hobotnica::Hobotnica(signature_distance(X, genes, metric), labels)
}


#' Empirical p-value with a finite-simulation correction.
#'
#' p = (1 + #{null >= observed}) / (1 + n_draws). The +1 in both places is the
#' standard correction (Phipson & Smyth 2010): it is conservative, cannot return
#' zero, and makes the attainable floor explicit as 1/(1+n_draws).
empirical_p <- function(observed, null_scores) {
  null_scores <- null_scores[is.finite(null_scores)]
  if (!length(null_scores)) return(NA_real_)
  (1 + sum(null_scores >= observed)) / (1 + length(null_scores))
}


#' Deterministic per-analysis seed, so any null can be regenerated exactly.
derive_seed <- function(master_seed, ...) {
  key <- paste(c(master_seed, ...), collapse = "|")
  # A stable polynomial string hash. R has no built-in stable string hash, and an
  # FNV-style 32-bit hash is NOT usable here: R has no unsigned integer type, so
  # h * 16777619 silently exceeds both .Machine$integer.max and the 2^53 exact-
  # double range, producing NA and an invalid seed. The multiplier below keeps
  # every intermediate under ~2.8e11, well inside exact double arithmetic.
  MOD <- 2147483647        # 2^31 - 1, Mersenne prime
  h <- 7
  for (ch in utf8ToInt(key)) {
    h <- (h * 131 + ch) %% MOD
  }
  # set.seed() rejects 0 and needs a valid integer.
  as.integer(if (h == 0) 1 else h)
}


#' Random matched-length gene-set null.
#'
#' Draws `n_draws` gene sets of size `len` without replacement from `universe`,
#' scores each with the identical distance + Hobotnica pipeline, and returns the
#' scores. Draws are generated single-threaded in deterministic chunks; only
#' scoring is parallelised, so the result does not depend on `n_cores`.
random_geneset_null <- function(X, universe, len, labels, metric = "euclidean",
                                n_draws = 10000L, seed = 1L, n_cores = 1L,
                                chunk_size = 10000L) {
  universe <- intersect(universe, colnames(X))
  if (len > length(universe)) {
    return(structure(numeric(0),
                     reason = sprintf("signature length %d exceeds eligible universe %d",
                                      len, length(universe))))
  }
  # Draw INTEGER column positions, not gene names. Subsetting a matrix by
  # position avoids a character match against ~20-60k column names on every one
  # of up to 100,000 draws, and keeps each chunk's draw store compact.
  pos <- match(universe, colnames(X))
  out <- numeric(0)
  n_chunks <- ceiling(n_draws / chunk_size)
  for (ci in seq_len(n_chunks)) {
    this_n <- min(chunk_size, n_draws - length(out))
    if (this_n <= 0L) break
    # Deterministic per-chunk seed: identical draws for any core count.
    # Modular to stay inside .Machine$integer.max, which set.seed() requires.
    set.seed(as.integer((seed + ci) %% 2147483647L))
    idx <- matrix(NA_integer_, nrow = len, ncol = this_n)
    for (j in seq_len(this_n)) idx[, j] <- sample(pos, len, replace = FALSE)
    out <- c(out, .score_columns(X, idx, labels, metric, n_cores))
  }
  out
}


#' Score a matrix of draws (len x n_draws integer column positions).
#'
#' Parallelised at COARSE grain: the draws are split into `n_cores` contiguous
#' blocks and each block is scored by one worker in a tight loop. The obvious
#' implementation - one mclapply task per draw - was measured to be dominated by
#' fork/serialisation overhead: 2.2 ms per draw on 5 cores for a 41-gene
#' signature at n=124 samples, versus ~1.5 ms single-threaded, i.e. parallelism
#' was making it slower per unit work. Contiguous blocks preserve draw order, so
#' the returned vector is identical regardless of core count.
.score_columns <- function(X, idx, labels, metric, n_cores) {
  n <- ncol(idx)
  score_block <- function(cols) {
    vapply(cols, function(j) {
      Hobotnica::Hobotnica(signature_distance(X, idx[, j], metric), labels)
    }, numeric(1))
  }
  if (n_cores > 1L && n >= n_cores * 4L) {
    blocks <- split(seq_len(n), cut(seq_len(n), n_cores, labels = FALSE))
    unlist(parallel::mclapply(blocks, score_block, mc.cores = n_cores),
           use.names = FALSE)
  } else {
    score_block(seq_len(n))
  }
}


#' Label-permutation null for one fixed signature.
#'
#' Answers a different question from the random-gene-set null: "does this
#' signature separate THESE labels better than chance labellings?" rather than
#' "does it separate better than an arbitrary gene set of the same size?".
#' Reported separately and never merged with the primary null. The distance
#' matrix is computed once because only the labels change.
label_permutation_null <- function(X, genes, labels, metric = "euclidean",
                                   n_perm = 10000L, seed = 1L, n_cores = 1L,
                                   chunk_size = 10000L) {
  genes <- intersect(genes, colnames(X))
  if (!length(genes)) return(numeric(0))
  # The distance matrix is fixed: only the labels change, so it is computed once.
  dm <- signature_distance(X, genes, metric)
  out <- numeric(0)
  n_chunks <- ceiling(n_perm / chunk_size)
  for (ci in seq_len(n_chunks)) {
    this_n <- min(chunk_size, n_perm - length(out))
    if (this_n <= 0L) break
    set.seed(as.integer((seed + ci) %% 2147483647L))
    # Permutations are stored as ONE integer matrix (n_samples x this_n), not as
    # a list of `this_n` separate factor objects. The list form allocated 10,000
    # small R objects per chunk, which each forked worker then had to carry; that
    # was a measured cause of the run being killed for memory on this 16 GB
    # machine. Integer codes are mapped back through levels() only at use.
    lv <- levels(labels)
    codes <- as.integer(labels)
    pm <- matrix(NA_integer_, nrow = length(codes), ncol = this_n)
    for (j in seq_len(this_n)) pm[, j] <- sample(codes)
    score_block <- function(ix) {
      vapply(ix, function(j) {
        Hobotnica::Hobotnica(dm, factor(lv[pm[, j]], levels = lv))
      }, numeric(1))
    }
    scores <- if (n_cores > 1L && this_n >= n_cores * 4L) {
      blocks <- split(seq_len(this_n), cut(seq_len(this_n), n_cores, labels = FALSE))
      unlist(parallel::mclapply(blocks, score_block, mc.cores = n_cores),
             use.names = FALSE)
    } else {
      score_block(seq_len(this_n))
    }
    out <- c(out, scores)
  }
  out
}


#' Extract top-N signatures from a Stage 2 DE result table.
#'
#' Ordering is fully deterministic: ascending p-value, then descending |log2FC|,
#' then gene name. Without the tie-breakers, genes with identical p-values would
#' enter or leave a top-N list according to row order, which is not a scientific
#' criterion.
#'
#' @param de data.frame with columns gene, log2FC, pvalue, padj.
#' @param lengths integer vector of N values.
#' @param eligible character vector; genes not in this set are dropped first.
#' @return list(signatures = named list, accounting = data.frame)
extract_signatures <- function(de, lengths, eligible, alpha = 0.05,
                               min_full_set = 10L) {
  n_rows_in <- nrow(de)
  de <- de[!is.na(de$pvalue), , drop = FALSE]
  n_with_p <- nrow(de)
  de <- de[de$gene %in% eligible, , drop = FALSE]
  n_eligible <- nrow(de)
  ord <- order(de$pvalue, -abs(de$log2FC), de$gene)
  de <- de[ord, , drop = FALSE]

  sigs <- list()
  notes <- list()
  for (N in lengths) {
    if (n_eligible < N) {
      notes[[paste0("top", N)]] <- sprintf(
        "skipped: only %d eligible genes, fewer than N=%d", n_eligible, N)
      next
    }
    sigs[[paste0("top", N)]] <- de$gene[seq_len(N)]
  }
  sig_set <- de$gene[!is.na(de$padj) & de$padj < alpha]
  if (length(sig_set) >= min_full_set) {
    sigs[[paste0("full_padj", alpha)]] <- sig_set
  } else {
    notes[[paste0("full_padj", alpha)]] <- sprintf(
      "skipped: full padj<%s set has %d genes (<%d minimum); not substituted",
      alpha, length(sig_set), min_full_set)
  }

  list(
    signatures = sigs,
    accounting = data.frame(
      n_de_rows = n_rows_in,
      n_with_pvalue = n_with_p,
      n_eligible = n_eligible,
      n_excluded_no_pvalue = n_rows_in - n_with_p,
      n_excluded_not_eligible = n_with_p - n_eligible,
      n_full_significant = length(sig_set),
      stringsAsFactors = FALSE
    ),
    notes = notes
  )
}
