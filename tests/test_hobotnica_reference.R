#!/usr/bin/env Rscript
# =============================================================================
# test_hobotnica_reference.R
# =============================================================================
# Validates the installed Hobotnica package BEFORE it is used on real data, and
# empirically establishes what its H-score actually means on this installation.
#
# This matters because the package README states the score is "close to null when
# the annotation is random and close to one when annotation is correct", but
# reading R/Hobotnica.R the normalisation is
#
#     H = 1 - (inclass_rank_sum - min) / (max - min)
#
# with min = M(M+1) and max = M(2N-M+1), where N is the number of sample pairs
# and M the number of within-class pairs. Under a random annotation the expected
# within-class rank sum is M(N+1), which gives
#
#     E[H] = 1 - (N-M)/(2N-2M) = 0.5,  not 0.
#
# If that derivation is right, then a chance-level H-score is ~0.5 on this code,
# and an unqualified statement like "H = 0.6 shows separation" would be badly
# wrong. The derivation is therefore checked empirically here rather than
# trusted, because every downstream interpretation depends on it.
#
# Checks performed:
#   1. The package's OWN documented example (iris) runs and returns a finite
#      score in [0, 1].
#   2. Perfect separation -> H near 1.
#   3. Random annotation -> the empirical mean H, reported explicitly, with the
#      derivation above asserted to within Monte Carlo error.
#   4. Invariance: H is unchanged by relabelling classes and by permuting the
#      sample order consistently.
#   5. Timing at this study's data scale, to size the permutation budget.
#   6. Documents two defects found in the reference implementation (details in
#      the final report) without depending on them.
#
# Usage: Rscript tests/test_hobotnica_reference.R
# Exit code 0 = all assertions passed.
# =============================================================================

suppressWarnings(suppressMessages({
  library(Hobotnica)
}))

set.seed(20261111)
failures <- character(0)
note <- function(...) cat(..., "\n", sep = "")
check <- function(cond, msg) {
  if (!isTRUE(cond)) failures <<- c(failures, msg)
  cat(sprintf("  [%s] %s\n", if (isTRUE(cond)) "PASS" else "FAIL", msg))
}

cat("Hobotnica package version:",
    as.character(utils::packageVersion("Hobotnica")), "\n\n")

# --- 1. the package's own documented example ---------------------------------
cat("1. Package's own documented example (iris)\n")
data(iris)
d_iris <- dist(iris[, -5])
h_iris <- Hobotnica(d_iris, iris[, 5])
note("  Hobotnica(dist(iris[,-5]), iris[,5]) = ", signif(h_iris, 6))
check(is.finite(h_iris) && h_iris >= 0 && h_iris <= 1,
      "iris example returns a finite score in [0,1]")
check(h_iris > 0.9, "iris (3 well-separated species) scores > 0.9")

# --- 2. perfect separation ---------------------------------------------------
cat("\n2. Perfect separation\n")
n <- 40
# two tight, far-apart clusters in one dimension
x <- c(rnorm(n / 2, mean = 0, sd = 0.01), rnorm(n / 2, mean = 100, sd = 0.01))
lab <- rep(c("A", "B"), each = n / 2)
h_perfect <- Hobotnica(dist(x), lab)
note("  H(two far-apart tight clusters) = ", signif(h_perfect, 6))
check(h_perfect > 0.99, "perfect separation gives H > 0.99")

# --- 3. random annotation: what is chance level? -----------------------------
cat("\n3. Random annotation (the interpretive question)\n")
set.seed(1)
m <- matrix(rnorm(40 * 200), nrow = 200, ncol = 40)   # pure noise, genes x samples
colnames(m) <- paste0("s", seq_len(40))
dm <- as.matrix(dist(t(m)))
rand_scores <- replicate(400, Hobotnica(dm, sample(rep(c("A", "B"), each = 20))))
mean_rand <- mean(rand_scores)
sd_rand <- sd(rand_scores)
note("  n=400 random annotations on a noise matrix:")
note("    mean H = ", signif(mean_rand, 5),
     "  sd = ", signif(sd_rand, 5),
     "  range = [", signif(min(rand_scores), 4), ", ",
     signif(max(rand_scores), 4), "]")
# The analytic prediction is 0.5; allow 3 Monte Carlo standard errors.
se <- sd_rand / sqrt(length(rand_scores))
check(abs(mean_rand - 0.5) < max(3 * se, 0.01),
      sprintf("chance-level H is 0.5, not 0 (observed %.4f, predicted 0.5, 3*SE = %.4f)",
              mean_rand, 3 * se))
check(mean_rand > 0.3,
      "the README's 'close to null when annotation is random' does NOT describe this code")

# --- 4. invariance -----------------------------------------------------------
cat("\n4. Invariance properties\n")
lab2 <- ifelse(lab == "A", "GroupOne", "GroupTwo")
check(isTRUE(all.equal(Hobotnica(dist(x), lab), Hobotnica(dist(x), lab2))),
      "H is invariant to class label names")
ord <- sample(seq_along(x))
check(isTRUE(all.equal(Hobotnica(dist(x), lab),
                       Hobotnica(dist(x[ord]), lab[ord]))),
      "H is invariant to consistent reordering of samples")
# Class imbalance changes M, so H is NOT expected to be invariant to group sizes;
# recorded as a property, not asserted as a bug.
h_imbal <- Hobotnica(dist(x), c(rep("A", 10), rep("B", 30)))
note("  H with a mislabelled 10/30 split of the same data = ", signif(h_imbal, 5),
     "  (vs ", signif(h_perfect, 5), " for the correct 20/20 split)")

# --- 5. timing at this study's scale ----------------------------------------
cat("\n5. Timing at this study's data scale\n")
for (ns in c(30, 88, 124)) {
  mm <- matrix(rnorm(500 * ns), nrow = 500, ncol = ns)
  colnames(mm) <- paste0("s", seq_len(ns))
  lb <- sample(rep(c("A", "B"), length.out = ns))
  t0 <- Sys.time()
  reps <- 50
  for (i in seq_len(reps)) {
    idx <- sample(seq_len(500), 200)
    dmm <- dist(t(mm[idx, , drop = FALSE]))
    invisible(Hobotnica(dmm, lb))
  }
  per <- as.numeric(difftime(Sys.time(), t0, units = "secs")) / reps
  note("  n_samples=", ns, ", 200-gene signature: ", signif(per * 1000, 3),
       " ms per (dist + H) -> ", signif(per * 10000 / 60, 3),
       " min per 10,000 draws")
}

# --- 6. defects found in the reference implementation ------------------------
cat("\n6. Reference-implementation defects (documented, not depended on)\n")
exported <- ls(asNamespace("Hobotnica"))
note("  exported/namespace objects: ", paste(sort(exported), collapse = ", "))
check(!("Hobot_distr" %in% getNamespaceExports("Hobotnica")),
      "Hobot_distr is NOT exported (it calls Hobotnica(...)$total on a numeric and would error)")
check(!("Hobot_pval" %in% getNamespaceExports("Hobotnica")),
      "Hobot_pval is NOT exported (it computes mean(null <= observed), the complement of a p-value)")
# GenerateDistributionByPermutations references an undefined `signature`; it only
# survives because methods::signature exists as a function, so length() is 1.
gd_src <- paste(deparse(args(Hobotnica::GenerateDistributionByPermutations)), collapse = " ")
note("  GenerateDistributionByPermutations formals: ", gd_src)
check(!grepl("signature", gd_src),
      "GenerateDistributionByPermutations has no `signature` argument, yet its body validates length(signature)")

cat("\n", strrep("=", 76), "\n", sep = "")
if (length(failures)) {
  cat("FAILED (", length(failures), "):\n", sep = "")
  for (f in failures) cat("  - ", f, "\n", sep = "")
  quit(status = 1L)
}
cat("All Hobotnica reference checks passed.\n")
cat("KEY CALIBRATION FACT for every downstream interpretation: on this\n")
cat("implementation a chance-level H-score is ~", signif(mean_rand, 3),
    " (not 0), so H must always be\n", sep = "")
cat("read against its own matched-length empirical null, never against 0.\n")
quit(status = 0L)
