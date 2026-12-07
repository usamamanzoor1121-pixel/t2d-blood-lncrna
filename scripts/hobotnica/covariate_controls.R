#!/usr/bin/env Rscript
# =============================================================================
# covariate_controls.R — Stage 5: covariate negative controls (review Phase 3.5)
# =============================================================================
# "Where sex/age metadata exist, compute H-scores for those labels; a comparable
#  H-score flags potential confounding. H-score measures stratification, not
#  biological truth."
#
# The question: does a signature selected to separate T2D from Control also
# separate sex, or old from young, just as well? If it does, the signature is
# stratifying something other than (or as well as) diagnosis.
#
# TWO DESIGN POINTS THAT MAKE THE COMPARISON FAIR
#
#   1. SAME SAMPLES. A covariate is often available for only a subset of a
#      cohort (sex is published for 70 of GSE181143's 130 analysed samples). The
#      disease-label H is therefore recomputed on exactly the subset that has the
#      covariate, so the two scores describe the same samples.
#
#   2. COMPARE AGAINST EACH LABEL'S OWN NULL, NOT RAW H. The Hobotnica score
#      depends on group sizes through the within-class pair count, so H for a
#      28/42 sex split is not directly comparable to H for a 25/45 diagnosis
#      split even on identical samples. Each label gets its own matched-length
#      random-gene-set null on those samples, and the headline comparison is the
#      null-relative quantity (z and empirical p), not H itself. Raw H is still
#      reported, because hiding it would be worse.
#
# Usage:
#   Rscript scripts/hobotnica/covariate_controls.R [--draws 10000] [--cores 3]
# =============================================================================

suppressWarnings(suppressMessages({ library(Hobotnica); library(parallel) }))
source("scripts/lib/cohort_io.R")
source("scripts/hobotnica/hobotnica_core.R")

args <- commandArgs(trailingOnly = TRUE)
getopt <- function(f, d) { i <- which(args == f)
  if (length(i) && length(args) > i[1]) args[i[1] + 1L] else d }
N_DRAWS <- as.integer(getopt("--draws", "10000"))
N_CORES <- as.integer(getopt("--cores", "3"))
OUT <- getopt("--out", "results/revised/hobotnica")
MASTER_SEED <- as.integer(getopt("--seed", "20261111"))
if ("--quick" %in% args) N_DRAWS <- 200L

DE_DIR <- "results/revised/differential_expression"
COVAR <- "results/revised/metadata/per_sample_covariates.csv"
LENGTHS <- c(50L, 100L, 200L, 500L)
METRIC <- "euclidean"
MIN_PER_GROUP <- 4L
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

cat("Stage 5: covariate negative controls\n")
cat("  draws:", N_DRAWS, " cores:", N_CORES, " seed:", MASTER_SEED, "\n\n")

harm <- load_harmonisation_map()
cv <- read.csv(COVAR, stringsAsFactors = FALSE)

rows <- list(); skipped <- list()

for (acc in WHOLE_BLOOD_COHORTS) {
  sub <- cv[cv$cohort == acc, , drop = FALSE]
  if (!nrow(sub)) {
    skipped[[length(skipped) + 1L]] <- data.frame(
      cohort = acc, covariate = NA,
      reason = "no rows in per_sample_covariates.csv", stringsAsFactors = FALSE)
    next
  }
  # Which alternative labels are usable here?
  alt <- list()
  sx <- sub[!is.na(sub$sex) & nzchar(sub$sex), ]
  if (nrow(sx) && length(unique(sx$sex)) == 2L &&
      min(table(sx$sex)) >= MIN_PER_GROUP) {
    alt$sex <- setNames(sx$sex, sx$sample_id)
  } else {
    skipped[[length(skipped) + 1L]] <- data.frame(
      cohort = acc, covariate = "sex",
      reason = sprintf("unusable: %d samples with sex, %s",
                       nrow(sx),
                       if (nrow(sx)) paste0("smallest group ", min(table(sx$sex)))
                       else "none"),
      stringsAsFactors = FALSE)
  }
  ag <- sub[!is.na(sub$age), ]
  if (nrow(ag) >= 2 * MIN_PER_GROUP) {
    # Median split within cohort. A median split is a crude dichotomisation, but
    # Hobotnica needs a categorical annotation and the alternative (binning by an
    # external age cut-off) would create wildly unequal groups in these cohorts.
    med <- median(ag$age)
    lab <- ifelse(ag$age > med, "older", "younger")
    if (length(unique(lab)) == 2L && min(table(lab)) >= MIN_PER_GROUP) {
      alt$age_category <- setNames(lab, ag$sample_id)
    } else {
      skipped[[length(skipped) + 1L]] <- data.frame(
        cohort = acc, covariate = "age_category",
        reason = sprintf("median split at %.1f leaves a group below %d",
                         med, MIN_PER_GROUP), stringsAsFactors = FALSE)
    }
  } else {
    skipped[[length(skipped) + 1L]] <- data.frame(
      cohort = acc, covariate = "age_category",
      reason = sprintf("only %d samples with age", nrow(ag)),
      stringsAsFactors = FALSE)
  }
  if (!length(alt)) next

  cat("==== ", acc, " ====\n", sep = "")
  uni_stage2 <- stage2_gene_universe(acc, harm = harm)
  co <- load_cohort(acc, harm = harm, gene_subset = uni_stage2)
  Xz <- t(co$zmat)
  eligible <- setdiff(colnames(Xz), co$zero_variance_genes)

  # Disease signatures from the unadjusted model, one per method x length.
  sigs <- list()
  for (f in list.files(DE_DIR, pattern = paste0("^", acc, "__.*__unadj[.]csv[.]gz$"),
                       full.names = TRUE)) {
    method <- sub(paste0("^", acc, "__"), "",
                  sub("__unadj[.]csv[.]gz$", "", basename(f)))
    de <- read.csv(f, stringsAsFactors = FALSE)
    de$gene <- as.character(harmonise_names(de$gene, harm))
    de <- de[!duplicated(de$gene) & !is.na(de$pvalue) & de$gene %in% eligible, ]
    de <- de[order(de$pvalue, -abs(de$log2FC), de$gene), ]
    for (N in LENGTHS) {
      if (nrow(de) < N) next
      sigs[[paste(method, N, sep = "|")]] <- list(method = method, N = N,
                                                  genes = de$gene[seq_len(N)])
    }
  }

  for (cvname in names(alt)) {
    lab_map <- alt[[cvname]]
    keep <- intersect(co$samples, names(lab_map))
    if (length(keep) < 2 * MIN_PER_GROUP) next
    Xs <- Xz[keep, , drop = FALSE]
    lab_cov <- factor(unname(lab_map[keep]))
    lab_dis <- factor(as.character(co$labels)[match(keep, co$samples)],
                      levels = c("Control", "T2D"))
    if (nlevels(lab_dis) < 2L || min(table(lab_dis)) < MIN_PER_GROUP) next
    cat("  ", cvname, ": ", length(keep), " samples, covariate groups ",
        paste(paste0(names(table(lab_cov)), "=", as.integer(table(lab_cov))),
              collapse = "/"),
        "; diagnosis on the same samples ",
        paste(paste0(names(table(lab_dis)), "=", as.integer(table(lab_dis))),
              collapse = "/"), "\n", sep = "")

    for (lt in c("diagnosis", cvname)) {
      lb <- if (lt == "diagnosis") lab_dis else lab_cov
      for (N in LENGTHS) {
        sd_ <- derive_seed(MASTER_SEED, acc, "covctl", cvname, lt, N)
        nv <- random_geneset_null(Xs, eligible, N, lb, METRIC,
                                  n_draws = N_DRAWS, seed = sd_, n_cores = N_CORES)
        if (!length(nv)) next
        for (k in names(sigs)) {
          s <- sigs[[k]]
          if (s$N != N) next
          h <- h_score(Xs, s$genes, lb, METRIC)
          rows[[length(rows) + 1L]] <- data.frame(
            cohort = acc, covariate = cvname, label_scored = lt,
            n_samples = length(keep),
            group_sizes = paste(as.integer(table(lb)), collapse = "/"),
            method = s$method, signature_length = N,
            h_score = h, null_mean = mean(nv), null_sd = sd(nv),
            z_vs_null = if (sd(nv) > 0) (h - mean(nv)) / sd(nv) else NA_real_,
            p_empirical = empirical_p(h, nv), n_draws = length(nv),
            stringsAsFactors = FALSE)
        }
      }
    }
  }
  rm(co, Xz); invisible(gc(verbose = FALSE))
}

res <- if (length(rows)) do.call(rbind, rows) else NULL
write.csv(if (length(skipped)) do.call(rbind, skipped) else
            data.frame(cohort = character(0), covariate = character(0),
                       reason = character(0)),
          file.path(OUT, "covariate_controls_skipped.csv"), row.names = FALSE)

if (is.null(res)) {
  cat("\nNo covariate control analyses were possible; reasons recorded.\n")
  quit(status = 0L)
}
# BH within cohort x covariate x label family
res$padj <- NA_real_
for (k in unique(paste(res$cohort, res$covariate, res$label_scored))) {
  i <- which(paste(res$cohort, res$covariate, res$label_scored) == k)
  res$padj[i] <- p.adjust(res$p_empirical[i], method = "BH")
}
write.csv(res, file.path(OUT, "covariate_controls.csv"), row.names = FALSE)

cat("\n", strrep("=", 96), "\n", sep = "")
cat("DOES A DISEASE SIGNATURE ALSO STRATIFY SEX OR AGE?\n")
cat("Compared on identical samples, each against its OWN matched null.\n")
cat(strrep("=", 96), "\n", sep = "")
agg <- aggregate(cbind(h_score, z_vs_null, p_empirical) ~
                   cohort + covariate + label_scored, data = res, FUN = mean)
agg <- agg[order(agg$cohort, agg$covariate, agg$label_scored), ]
print(agg, row.names = FALSE, digits = 4)

cat("\nper-cohort contrast (mean z vs null, averaged over methods and lengths):\n")
for (a in unique(res$cohort)) {
  for (cvn in unique(res$covariate[res$cohort == a])) {
    d <- res[res$cohort == a & res$covariate == cvn, ]
    zd <- mean(d$z_vs_null[d$label_scored == "diagnosis"])
    zc <- mean(d$z_vs_null[d$label_scored == cvn])
    flag <- if (is.finite(zc) && is.finite(zd) && zc >= 0.5 * zd && zc > 2)
      "  <-- POTENTIAL CONFOUNDING INDICATOR" else ""
    cat(sprintf("  %-11s %-13s diagnosis z=%6.2f   %s z=%6.2f%s\n",
                a, cvn, zd, cvn, zc, flag))
  }
}
cat("\nReminder: a comparable H-score for a covariate label flags that the\n")
cat("signature stratifies something besides diagnosis. It is an indicator, not\n")
cat("proof of biological confounding, and the converse does not hold either.\n")
cat("\nwrote ", file.path(OUT, "covariate_controls.csv"), "\n", sep = "")
