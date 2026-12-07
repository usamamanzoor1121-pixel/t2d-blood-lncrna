#!/usr/bin/env Rscript
# =============================================================================
# null_baseline.R — the no-structure H baseline for each cohort's group sizes
# =============================================================================
# WHY THIS IS NECESSARY, AND WHAT IT CORRECTS
#
# The per-cohort random-gene-set null mean looked like a clean diagnostic of
# global confounding: random gene sets scored against the TRUE labels, so a null
# mean above chance would mean an arbitrary gene set already separates cases from
# controls. The observed values were striking - 0.5058 for GSE221521 (74/50),
# 0.7218 for GSE154881 (5/5) - and that reading is right for balanced cohorts.
#
# But GSE153315 (20/10) returned a null mean of 0.4660, BELOW the 0.501 chance
# level measured on balanced groups. A null mean cannot be "below chance" in any
# meaningful sense, so chance itself must depend on the group sizes. It does: the
# Hobotnica normalisation uses the within-class pair count M = sum(n_i choose 2),
# and the within-class pairs of a PARTITION are not a uniformly random subset of
# all sample pairs, so the expectation of H under no structure drifts away from
# 0.5 as the groups become unbalanced.
#
# Interpreting the raw null mean as a confounding score would therefore have
# confused two different things: genuine transcriptome-wide structure aligned
# with diagnosis, and a purely combinatorial consequence of unequal group sizes.
#
# This script measures the baseline directly. For each cohort's EXACT group
# sizes it builds a pure-noise expression matrix (no structure of any kind, by
# construction), draws matched-length random gene sets, and scores them with the
# same pipeline. The resulting mean is what H returns when there is nothing to
# find. The diagnostic quantity is then
#
#     excess = observed null mean - no-structure baseline
#
# which is zero for a cohort with no global case/control structure whatever its
# balance, and positive only when such structure genuinely exists.
#
# Usage: Rscript scripts/hobotnica/null_baseline.R [--draws 20000] [--cores 3]
# =============================================================================

suppressWarnings(suppressMessages({ library(Hobotnica); library(parallel) }))
source("scripts/lib/cohort_io.R")
source("scripts/hobotnica/hobotnica_core.R")

args <- commandArgs(trailingOnly = TRUE)
getopt <- function(f, d) { i <- which(args == f)
  if (length(i) && length(args) > i[1]) args[i[1] + 1L] else d }
N_DRAWS <- as.integer(getopt("--draws", "20000"))
N_CORES <- as.integer(getopt("--cores", "3"))
OUT <- getopt("--out", "results/revised/hobotnica")
MASTER_SEED <- as.integer(getopt("--seed", "20261111"))
N_NOISE_GENES <- as.integer(getopt("--noise-genes", "4000"))
if ("--quick" %in% args) { N_DRAWS <- 500L; N_NOISE_GENES <- 1500L }

LENGTHS <- c(50L, 100L, 200L, 500L)
METRIC <- "euclidean"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# Group sizes exactly as analysed (Stage 1 reconciled these against run logs).
GROUPS <- list(
  GSE221521 = c(74, 50), GSE280402 = c(8, 8), GSE154881 = c(5, 5),
  GSE153315 = c(20, 10), GSE185011 = c(5, 5), GSE184050 = c(25, 33),
  GSE181143 = c(55, 75), GSE114192 = c(52, 36)
)

cat("Stage 5: no-structure H baseline by group size\n")
cat("  draws:", N_DRAWS, " noise genes:", N_NOISE_GENES, " cores:", N_CORES, "\n\n")

rows <- list()
for (acc in names(GROUPS)) {
  n1 <- GROUPS[[acc]][1]; n2 <- GROUPS[[acc]][2]; n <- n1 + n2
  lab <- factor(c(rep("T2D", n1), rep("Control", n2)),
                levels = c("Control", "T2D"))
  # Pure noise, z-scored exactly as the real matrices are, so the only thing
  # differing from a real cohort is the presence of structure.
  set.seed(derive_seed(MASTER_SEED, acc, "noise"))
  M <- matrix(rnorm(N_NOISE_GENES * n), nrow = N_NOISE_GENES,
              dimnames = list(paste0("g", seq_len(N_NOISE_GENES)),
                              paste0("s", seq_len(n))))
  Z <- zscore_genes(M)
  X <- t(Z)
  uni <- colnames(X)

  for (L in LENGTHS) {
    sd_ <- derive_seed(MASTER_SEED, acc, "baseline", L, METRIC)
    nv <- random_geneset_null(X, uni, L, lab, METRIC, n_draws = N_DRAWS,
                              seed = sd_, n_cores = N_CORES)
    rows[[length(rows) + 1L]] <- data.frame(
      cohort = acc, n_case = n1, n_ctrl = n2,
      imbalance_ratio = max(n1, n2) / min(n1, n2),
      signature_length = L, n_draws = length(nv),
      baseline_mean = mean(nv), baseline_sd = sd(nv),
      baseline_q95 = quantile(nv, 0.95, names = FALSE),
      seed = sd_, stringsAsFactors = FALSE)
    cat("  ", acc, " (", n1, "/", n2, ") L=", L, ": baseline mean=",
        signif(mean(nv), 5), " sd=", signif(sd(nv), 4), "\n", sep = "")
  }
}
base <- do.call(rbind, rows)
write.csv(base, file.path(OUT, "null_baseline_by_group_size.csv"), row.names = FALSE)

# --- join to the observed nulls and report the excess -----------------------
obs_f <- file.path(OUT, "hscore_nulls_summary.csv")
if (file.exists(obs_f)) {
  obs <- read.csv(obs_f, stringsAsFactors = FALSE)
  obs <- obs[obs$signature_length %in% LENGTHS, ]
  j <- merge(obs[, c("cohort", "signature_length", "null_mean", "universe_size")],
             base[, c("cohort", "n_case", "n_ctrl", "imbalance_ratio",
                      "signature_length", "baseline_mean", "baseline_sd")],
             by = c("cohort", "signature_length"))
  j$excess_over_baseline <- j$null_mean - j$baseline_mean
  j$excess_in_baseline_sds <- j$excess_over_baseline / j$baseline_sd
  j <- j[order(-j$excess_over_baseline), ]
  write.csv(j, file.path(OUT, "null_excess_vs_baseline.csv"), row.names = FALSE)

  cat("\n", strrep("=", 104), "\n", sep = "")
  cat("GLOBAL CASE/CONTROL STRUCTURE PER COHORT, corrected for group-size imbalance\n")
  cat(strrep("=", 104), "\n", sep = "")
  agg <- aggregate(cbind(null_mean, baseline_mean, excess_over_baseline) ~
                     cohort + n_case + n_ctrl + imbalance_ratio, data = j, FUN = mean)
  agg <- agg[order(-agg$excess_over_baseline), ]
  print(agg, row.names = FALSE, digits = 4)
  cat("\n`excess_over_baseline` is the diagnostic: how much better an ARBITRARY\n")
  cat("gene set separates this cohort's real cases from controls than it would\n")
  cat("on structureless data with the identical group sizes. Near zero means no\n")
  cat("transcriptome-wide group difference; clearly positive means the cohort\n")
  cat("carries global structure that any signature drawn from it inherits.\n")
  cat("\nwrote ", file.path(OUT, "null_excess_vs_baseline.csv"), "\n", sep = "")
} else {
  cat("\n(observed nulls not yet available; baseline written, join deferred)\n")
}
cat("wrote ", file.path(OUT, "null_baseline_by_group_size.csv"), "\n", sep = "")
