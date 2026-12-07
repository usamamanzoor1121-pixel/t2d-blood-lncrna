#!/usr/bin/env Rscript
# =============================================================================
# run_hobotnica.R — Stage 5: Hobotnica signature-quality evaluation
# =============================================================================
# Implements review Phase 3 (Hobotnica-based signature quality selection).
# Plan and all pre-specified choices: docs/stage5_execution_plan.md.
#
# For every cohort x DE method x signature length x model, computes the published
# Hobotnica H-score and two empirical nulls, applies BH correction within the
# pre-specified family, and records every skipped or ineligible analysis.
#
# Design points that matter:
#  * The random matched-length gene-set null depends only on
#    (cohort, length, metric, labels) - NOT on which method or model produced the
#    observed signature. One null is therefore computed and shared, which makes
#    evaluating the composition-adjusted signatures essentially free and removes
#    a 4-5x redundant cost.
#  * Random draws are generated single-threaded from deterministic per-chunk
#    seeds; only scoring is parallelised. Results are bit-identical for any core
#    count.
#  * A chance-level H-score on this implementation is ~0.501, not 0
#    (tests/test_hobotnica_reference.R). Nothing here compares H to 0.
#  * GSE185011 is PBMC and is excluded from the whole-blood primary analysis,
#    run only as a labelled sensitivity analysis.
#
# Usage:
#   Rscript scripts/hobotnica/run_hobotnica.R [--draws N] [--perms N]
#       [--cores N] [--cohorts A,B] [--out DIR] [--quick]
# =============================================================================

suppressWarnings(suppressMessages({
  library(Hobotnica)
  library(parallel)
}))
source("scripts/lib/cohort_io.R")
source("scripts/hobotnica/hobotnica_core.R")

# --- arguments ---------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
getopt <- function(flag, default) {
  i <- which(args == flag)
  if (length(i) && length(args) > i[1]) args[i[1] + 1L] else default
}
N_DRAWS_FIXED <- as.integer(getopt("--draws", "100000"))
N_DRAWS_FULLSET <- as.integer(getopt("--draws-fullset", "10000"))
N_PERMS <- as.integer(getopt("--perms", "10000"))
N_CORES <- as.integer(getopt("--cores", "5"))
OUT <- getopt("--out", "results/revised/hobotnica")
MASTER_SEED <- as.integer(getopt("--seed", "20261111"))
QUICK <- "--quick" %in% args
if (QUICK) {               # smoke-test mode: tiny budgets, same code path
  N_DRAWS_FIXED <- 200L; N_DRAWS_FULLSET <- 200L; N_PERMS <- 200L
}
COHORT_ARG <- getopt("--cohorts", "")
COHORTS <- if (nzchar(COHORT_ARG)) strsplit(COHORT_ARG, ",")[[1]] else ALL_COHORTS
RESUME <- "--resume" %in% args

DE_DIR <- "results/revised/differential_expression"
ANN <- ANNOTATION_TABLE
LENGTHS <- c(50L, 100L, 200L, 500L)
ALPHA <- 0.05
PRIMARY_METRIC <- "euclidean"          # on z-scored expression
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
# Per-cohort checkpoints. This run takes hours at 100,000 draws, and a first
# attempt was killed by the OS for low memory, so each cohort's results are
# written as soon as it finishes; --resume then skips cohorts already on disk.
CKPT <- file.path(OUT, "checkpoints")
dir.create(CKPT, recursive = TRUE, showWarnings = FALSE)

cat("Stage 5: Hobotnica\n")
cat("  draws (fixed lengths) :", N_DRAWS_FIXED, "\n")
cat("  draws (full-sig sets) :", N_DRAWS_FULLSET, "\n")
cat("  label permutations    :", N_PERMS, "\n")
cat("  cores                 :", N_CORES, "\n")
cat("  master seed           :", MASTER_SEED, "\n")
cat("  cohorts               :", paste(COHORTS, collapse = ", "), "\n\n")

# --- annotation for the coding / non-coding split ---------------------------
ann <- read.csv(ANN, stringsAsFactors = FALSE)
coarse_of <- setNames(ann$coarse_class, ann$gene_symbol)

harm <- load_harmonisation_map()

rows <- list()        # H-score records
null_rows <- list()   # null distribution summaries
acct_rows <- list()   # gene accounting
skip_rows <- list()   # explicit record of every skipped analysis
t_start <- Sys.time()

for (acc in COHORTS) {
  ck <- file.path(CKPT, paste0(acc, "__hscores.csv"))
  if (RESUME && file.exists(ck)) {
    cat("==== ", acc, " (checkpoint exists; skipping) ====\n", sep = "")
    next
  }
  cat("==== ", acc, " ====\n", sep = "")
  # Stage 2's own filtered gene universe: median-of-ratios size factors depend on
  # which genes inform them, so using Stage 2's universe makes this expression
  # object bit-identical to the one its signatures were derived from (asserted in
  # tests/test_hobotnica_pipeline.R, max deviation 5e-15).
  uni_stage2 <- stage2_gene_universe(acc, harm = harm)
  co <- load_cohort(acc, harm = harm, gene_subset = uni_stage2)
  cat("  Stage 2 gene universe: ", length(uni_stage2), " genes\n", sep = "")
  cat("  samples: ", length(co$samples), " (T2D=", co$n_case,
      ", Control=", co$n_ctrl, "), tissue: ", co$tissue, "\n", sep = "")
  cat("  harmonisation: ", co$harmonisation$n_renamed, " symbols renamed, ",
      co$harmonisation$n_ensembl_only, " Ensembl-only loci, ",
      length(co$harmonisation$collisions), " vintage collisions\n", sep = "")

  # samples x genes orientation for distance computation. Only the z-scored
  # matrix is needed (the primary metric is Euclidean on z-scores); a raw-scale
  # transpose would be an unused full matrix copy and is not created.
  Xz <- t(co$zmat)
  zero_var <- co$zero_variance_genes

  de_files <- list.files(DE_DIR, pattern = paste0("^", acc, "__.*\\.csv\\.gz$"),
                         full.names = TRUE)
  if (!length(de_files)) {
    skip_rows[[length(skip_rows) + 1L]] <- data.frame(
      cohort = acc, method = NA, model = NA, signature = NA,
      reason = "no Stage 2 DE result files found", stringsAsFactors = FALSE)
    next
  }

  # --- collect every signature for this cohort first, so the shared nulls can
  # --- be computed once per distinct length
  sig_index <- list()
  cohort_eligible <- character(0)
  for (f in de_files) {
    bn <- basename(f)
    parts <- sub("\\.csv\\.gz$", "", sub(paste0("^", acc, "__"), "", bn))
    # parts is "<method>__<model>"
    sp <- strsplit(parts, "__")[[1]]
    if (length(sp) < 2L) next
    method <- sp[1]; model <- paste(sp[-1], collapse = "__")

    de <- read.csv(f, stringsAsFactors = FALSE)
    # Harmonise DE gene identifiers onto the same namespace as the matrix.
    # Collision-aware: the same rule applied to the matrix rownames, so the
    # DE table and the matrix stay in the same namespace. A naive rename would
    # map both members of a collided pair to one symbol, after which
    # de-duplication silently drops one and mislabels the survivor.
    hn <- harmonise_names(de$gene, harm)
    n_renamed_de <- attr(hn, "n_renamed")
    n_collide_de <- attr(hn, "n_collisions_not_renamed")
    de$gene <- as.character(hn)
    de <- de[!duplicated(de$gene), , drop = FALSE]

    eligible <- setdiff(intersect(de$gene, colnames(Xz)), zero_var)
    ex <- extract_signatures(de, LENGTHS, eligible, alpha = ALPHA)

    acct_rows[[length(acct_rows) + 1L]] <- cbind(
      data.frame(cohort = acc, method = method, model = model,
                 n_genes_in_matrix = ncol(Xz),
                 n_zero_variance_excluded = length(zero_var),
                 n_eligible_universe = length(eligible),
                 n_symbols_harmonised = n_renamed_de,
                 n_vintage_collisions_not_renamed = n_collide_de,
                 stringsAsFactors = FALSE),
      ex$accounting)

    for (nm in names(ex$notes)) {
      skip_rows[[length(skip_rows) + 1L]] <- data.frame(
        cohort = acc, method = method, model = model, signature = nm,
        reason = ex$notes[[nm]], stringsAsFactors = FALSE)
    }
    cohort_eligible <- union(cohort_eligible, eligible)
    for (nm in names(ex$signatures)) {
      sig_index[[length(sig_index) + 1L]] <- list(
        method = method, model = model, sig_name = nm,
        genes = ex$signatures[[nm]])
    }
  }
  if (!length(sig_index)) next

  # --- shared random-gene-set nulls, one per distinct (length, universe size) --
  lens <- vapply(sig_index, function(s) length(s$genes), integer(1))
  distinct_lens <- sort(unique(lens))
  cat("  signatures: ", length(sig_index), " across ", length(distinct_lens),
      " distinct lengths (", paste(distinct_lens, collapse = ", "), ")\n", sep = "")

  null_cache <- list()
  for (L in distinct_lens) {
    # Universe is the same for every method in a cohort by Stage 2's design;
    # take the union defensively and record it.
    # The eligible universe is identical for every method in a cohort (Stage 2
    # applies one filterByExpr per cohort), so it is stored once per cohort
    # rather than attached to each of ~29 signature records, which would hold
    # ~29 copies of a 17,000-element character vector in memory.
    uni <- cohort_eligible
    nd <- if (L %in% LENGTHS) N_DRAWS_FIXED else N_DRAWS_FULLSET
    sd_ <- derive_seed(MASTER_SEED, acc, "randnull", L, PRIMARY_METRIC)
    t0 <- Sys.time()
    nullv <- random_geneset_null(Xz, uni, L, co$labels, PRIMARY_METRIC,
                                 n_draws = nd, seed = sd_, n_cores = N_CORES)
    secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    null_cache[[as.character(L)]] <- nullv
    if (!length(nullv)) {
      skip_rows[[length(skip_rows) + 1L]] <- data.frame(
        cohort = acc, method = NA, model = NA, signature = paste0("len", L),
        reason = paste("random null unavailable:", attr(nullv, "reason")),
        stringsAsFactors = FALSE)
      next
    }
    null_rows[[length(null_rows) + 1L]] <- data.frame(
      cohort = acc, null_type = "random_geneset", metric = PRIMARY_METRIC,
      signature_length = L, n_draws_requested = nd, n_draws_used = length(nullv),
      universe_size = length(uni), seed = sd_,
      null_mean = mean(nullv), null_sd = sd(nullv),
      null_q50 = quantile(nullv, 0.50, names = FALSE),
      null_q95 = quantile(nullv, 0.95, names = FALSE),
      null_q99 = quantile(nullv, 0.99, names = FALSE),
      null_max = max(nullv), p_floor = 1 / (1 + length(nullv)),
      seconds = secs, stringsAsFactors = FALSE)
    cat("    null len=", L, ": n=", length(nullv), ", mean=",
        signif(mean(nullv), 4), ", q95=", signif(quantile(nullv, .95, names = FALSE), 4),
        " (", round(secs), "s)\n", sep = "")
  }

  # --- observed H-scores + p-values ------------------------------------------
  for (s in sig_index) {
    L <- length(s$genes)
    h <- h_score(Xz, s$genes, co$labels, PRIMARY_METRIC)
    nullv <- null_cache[[as.character(L)]]
    p_rand <- if (length(nullv)) empirical_p(h, nullv) else NA_real_

    sd_p <- derive_seed(MASTER_SEED, acc, s$method, s$model, s$sig_name, "perm")
    permv <- label_permutation_null(Xz, s$genes, co$labels, PRIMARY_METRIC,
                                    n_perm = N_PERMS, seed = sd_p, n_cores = N_CORES)
    p_perm <- if (length(permv)) empirical_p(h, permv) else NA_real_

    cls <- coarse_of[s$genes]
    rows[[length(rows) + 1L]] <- data.frame(
      cohort = acc, tissue = co$tissue, n_case = co$n_case, n_ctrl = co$n_ctrl,
      method = s$method, model = s$model, signature = s$sig_name,
      signature_length = L, metric = PRIMARY_METRIC,
      h_score = h,
      null_random_mean = if (length(nullv)) mean(nullv) else NA_real_,
      null_random_sd = if (length(nullv)) sd(nullv) else NA_real_,
      h_minus_null_mean = if (length(nullv)) h - mean(nullv) else NA_real_,
      z_vs_random_null = if (length(nullv) && sd(nullv) > 0)
        (h - mean(nullv)) / sd(nullv) else NA_real_,
      p_empirical_random = p_rand,
      n_draws_random = length(nullv),
      null_perm_mean = if (length(permv)) mean(permv) else NA_real_,
      p_empirical_perm = p_perm,
      n_perms = length(permv),
      n_protein_coding = sum(cls == "protein_coding", na.rm = TRUE),
      n_lncRNA = sum(cls == "lncRNA", na.rm = TRUE),
      n_pseudogene = sum(cls == "pseudogene", na.rm = TRUE),
      n_other_biotype = sum(!is.na(cls) & !(cls %in%
        c("protein_coding", "lncRNA", "pseudogene"))),
      n_unannotated = sum(is.na(cls)),
      seed_random_null = derive_seed(MASTER_SEED, acc, "randnull", L, PRIMARY_METRIC),
      seed_perm_null = sd_p,
      stringsAsFactors = FALSE)
    cat("    ", s$method, " ", s$model, " ", s$sig_name, " (L=", L, "): H=",
        signif(h, 4), ", p_rand=", signif(p_rand, 3),
        ", p_perm=", signif(p_perm, 3), "\n", sep = "")
  }
  # Checkpoint this cohort before moving on, so a kill loses at most one cohort.
  this_rows <- rows[vapply(rows, function(r) identical(as.character(r$cohort[1]), acc),
                           logical(1))]
  if (length(this_rows)) {
    write.csv(do.call(rbind, this_rows), ck, row.names = FALSE)
    cat("  checkpointed -> ", ck, "\n", sep = "")
  }
  this_nulls <- null_rows[vapply(null_rows,
    function(r) identical(as.character(r$cohort[1]), acc), logical(1))]
  if (length(this_nulls)) {
    write.csv(do.call(rbind, this_nulls),
              file.path(CKPT, paste0(acc, "__nulls.csv")), row.names = FALSE)
  }

  # Release this cohort's matrices before loading the next one. Fork-based
  # parallelism multiplies peak resident memory, and a first attempt at this run
  # was killed by the OS for low memory on this 16 GB machine.
  rm(co, Xz, null_cache, sig_index, cohort_eligible)
  invisible(gc(verbose = FALSE))
}

# Assemble from the checkpoints, so a --resume run produces a complete table
# rather than only the cohorts processed in the final invocation.
ck_files <- list.files(CKPT, pattern = "__hscores[.]csv$", full.names = TRUE)
hs <- if (length(ck_files)) {
  do.call(rbind, lapply(ck_files, read.csv, stringsAsFactors = FALSE))
} else {
  do.call(rbind, rows)
}
if (is.null(hs) || !nrow(hs)) stop("no H-scores were computed", call. = FALSE)
ck_nulls <- list.files(CKPT, pattern = "__nulls[.]csv$", full.names = TRUE)
if (length(ck_nulls)) {
  null_rows <- lapply(ck_nulls, read.csv, stringsAsFactors = FALSE)
}

# --- multiple-testing correction within the pre-specified family -------------
# Family = all method x length combinations within one cohort, one model, one
# null type (review Phase 3.2: "BH correction within cohort").
hs$family <- paste(hs$cohort, hs$model, sep = "|")
hs$padj_random_within_cohort <- NA_real_
hs$padj_perm_within_cohort <- NA_real_
hs$family_size <- NA_integer_
for (fam in unique(hs$family)) {
  i <- which(hs$family == fam)
  hs$family_size[i] <- length(i)
  hs$padj_random_within_cohort[i] <- p.adjust(hs$p_empirical_random[i], method = "BH")
  hs$padj_perm_within_cohort[i] <- p.adjust(hs$p_empirical_perm[i], method = "BH")
}
# Stricter sensitivity correction across everything at once (reported, not
# substituted for the pre-specified family).
hs$padj_random_global <- p.adjust(hs$p_empirical_random, method = "BH")

write.csv(hs, file.path(OUT, "hscores.csv"), row.names = FALSE)
if (length(null_rows)) {
  write.csv(do.call(rbind, null_rows), file.path(OUT, "hscore_nulls_summary.csv"),
            row.names = FALSE)
}
if (length(acct_rows)) {
  write.csv(do.call(rbind, acct_rows), file.path(OUT, "gene_accounting.csv"),
            row.names = FALSE)
}
if (length(skip_rows)) {
  write.csv(do.call(rbind, skip_rows), file.path(OUT, "skipped_analyses.csv"),
            row.names = FALSE)
} else {
  write.csv(data.frame(cohort = character(0), method = character(0),
                       model = character(0), signature = character(0),
                       reason = character(0)),
            file.path(OUT, "skipped_analyses.csv"), row.names = FALSE)
}

# --- pre-specified selection rule (Phase 3.3) -------------------------------
# Among signatures with BH-adjusted empirical p < 0.05 within that cohort:
# highest H; ties broken by shorter length, then method name. If none qualifies,
# record "no qualifying signature" - never forced.
sel <- list()
for (fam in unique(hs$family)) {
  sub <- hs[hs$family == fam, , drop = FALSE]
  acc <- sub$cohort[1]; mdl <- sub$model[1]
  ok <- sub[!is.na(sub$padj_random_within_cohort) &
            sub$padj_random_within_cohort < ALPHA, , drop = FALSE]
  if (!nrow(ok)) {
    sel[[length(sel) + 1L]] <- data.frame(
      cohort = acc, model = mdl, qualified = FALSE,
      selected_method = NA_character_, selected_signature = NA_character_,
      selected_length = NA_integer_, h_score = NA_real_,
      p_empirical_random = NA_real_, padj_random_within_cohort = NA_real_,
      n_candidates_tested = nrow(sub),
      note = "no qualifying signature (no BH-adjusted empirical p < 0.05)",
      stringsAsFactors = FALSE)
    next
  }
  ok <- ok[order(-ok$h_score, ok$signature_length, ok$method), , drop = FALSE]
  b <- ok[1, ]
  sel[[length(sel) + 1L]] <- data.frame(
    cohort = acc, model = mdl, qualified = TRUE,
    selected_method = b$method, selected_signature = b$signature,
    selected_length = b$signature_length, h_score = b$h_score,
    p_empirical_random = b$p_empirical_random,
    padj_random_within_cohort = b$padj_random_within_cohort,
    n_candidates_tested = nrow(sub),
    note = sprintf("%d of %d candidates qualified", nrow(ok), nrow(sub)),
    stringsAsFactors = FALSE)
}
selection <- do.call(rbind, sel)
write.csv(selection, file.path(OUT, "selection.csv"), row.names = FALSE)

# --- manifest ---------------------------------------------------------------
secs_total <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
esc <- function(s) gsub('"', '\\\\"', s)
writeLines(c(
  "{",
  sprintf('  "stage": "5_hobotnica",'),
  sprintf('  "run_timestamp_utc": "%s",', format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")),
  sprintf('  "master_seed": %d,', MASTER_SEED),
  sprintf('  "n_draws_fixed_lengths": %d,', N_DRAWS_FIXED),
  sprintf('  "n_draws_full_significant_sets": %d,', N_DRAWS_FULLSET),
  sprintf('  "n_label_permutations": %d,', N_PERMS),
  sprintf('  "n_cores": %d,', N_CORES),
  sprintf('  "primary_metric": "euclidean on per-gene z-scored log2 expression",'),
  sprintf('  "signature_lengths": [%s],', paste(LENGTHS, collapse = ", ")),
  sprintf('  "alpha": %s,', ALPHA),
  sprintf('  "p_value_form": "(1 + #{null >= observed}) / (1 + n_draws); never zero",'),
  sprintf('  "bh_family": "cohort x model x null type",'),
  sprintf('  "chance_level_h": "~0.501 empirically (tests/test_hobotnica_reference.R); H is never compared to 0",'),
  sprintf('  "cohorts_analysed": [%s],',
          paste(sprintf('"%s"', unique(hs$cohort)), collapse = ", ")),
  sprintf('  "whole_blood_primary": [%s],',
          paste(sprintf('"%s"', WHOLE_BLOOD_COHORTS), collapse = ", ")),
  sprintf('  "pbmc_sensitivity_only": [%s],',
          paste(sprintf('"%s"', PBMC_COHORTS), collapse = ", ")),
  sprintf('  "n_analyses": %d,', nrow(hs)),
  sprintf('  "n_skipped_recorded": %d,', length(skip_rows)),
  sprintf('  "r_version": "%s",', getRversion()),
  sprintf('  "hobotnica_version": "%s",', as.character(packageVersion("Hobotnica"))),
  sprintf('  "total_seconds": %.1f', secs_total),
  "}"), file.path(OUT, "run_manifest.json"))

cat("\n", strrep("=", 80), "\n", sep = "")
cat("analyses computed : ", nrow(hs), "\n", sep = "")
cat("skipped recorded  : ", length(skip_rows), "\n", sep = "")
cat("elapsed           : ", round(secs_total / 60, 1), " min\n", sep = "")
cat("wrote             : ", OUT, "/{hscores,hscore_nulls_summary,gene_accounting,",
    "skipped_analyses,selection}.csv + run_manifest.json\n", sep = "")
