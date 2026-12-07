#!/usr/bin/env Rscript
# =============================================================================
# test_hobotnica_pipeline.R — automated tests for the Stage 5 implementation
# =============================================================================
# Covers the properties the Stage 5 results actually depend on:
#   1. Reproducibility: identical nulls for the same seed regardless of core
#      count, and identical across repeat runs.
#   2. Seed sensitivity: a different seed gives a different null (so the seed is
#      really being used).
#   3. p-value calculus: never zero, correct floor, correct direction.
#   4. derive_seed: deterministic, collision-free on the keys actually used, and
#      inside the integer range set.seed() demands.
#   5. Signature extraction: deterministic ordering, exact lengths, explicit
#      skip records, no silent substitution.
#   6. Schema validation of the shared cohort loader, plus a numeric
#      cross-check of its normalisation against the committed Stage 2 output.
#   7. Gene-identifier harmonisation behaviour, including vintage collisions.
#
# Usage: Rscript tests/test_hobotnica_pipeline.R
# Exit 0 = all pass.
# =============================================================================

suppressWarnings(suppressMessages({ library(Hobotnica); library(parallel) }))
source("scripts/lib/cohort_io.R")
source("scripts/hobotnica/hobotnica_core.R")

failures <- character(0)
check <- function(cond, msg) {
  ok <- isTRUE(cond)
  if (!ok) failures <<- c(failures, msg)
  cat(sprintf("  [%s] %s\n", if (ok) "PASS" else "FAIL", msg))
}
note <- function(...) cat("        ", ..., "\n", sep = "")

set.seed(1)
# A small synthetic cohort: 300 genes x 24 samples, with a planted signal in 20
# genes so that scores are not all degenerate.
G <- 300; S <- 24
M <- matrix(rnorm(G * S), nrow = G,
            dimnames = list(paste0("g", seq_len(G)), paste0("s", seq_len(S))))
lab <- factor(rep(c("Control", "T2D"), each = S / 2), levels = c("Control", "T2D"))
M[1:20, lab == "T2D"] <- M[1:20, lab == "T2D"] + 2.5
X <- t(M)
uni <- colnames(X)

cat("1. Reproducibility of the random-gene-set null\n")
n1 <- random_geneset_null(X, uni, 30L, lab, "euclidean", 600L, seed = 99L, n_cores = 1L)
n5 <- random_geneset_null(X, uni, 30L, lab, "euclidean", 600L, seed = 99L, n_cores = 4L)
n1b <- random_geneset_null(X, uni, 30L, lab, "euclidean", 600L, seed = 99L, n_cores = 1L)
check(length(n1) == 600L, "null returns exactly the requested number of draws")
check(identical(n1, n1b), "same seed, repeated run -> identical null")
check(identical(n1, n5),
      "same seed, 1 core vs 4 cores -> IDENTICAL null (core-count invariance)")
nd <- random_geneset_null(X, uni, 30L, lab, "euclidean", 600L, seed = 100L, n_cores = 1L)
check(!identical(n1, nd), "a different seed gives a different null")
note("null mean = ", signif(mean(n1), 5), ", sd = ", signif(sd(n1), 5))

cat("\n2. Reproducibility of the label-permutation null\n")
g20 <- paste0("g", 1:20)
p1 <- label_permutation_null(X, g20, lab, "euclidean", 400L, seed = 7L, n_cores = 1L)
p4 <- label_permutation_null(X, g20, lab, "euclidean", 400L, seed = 7L, n_cores = 4L)
check(identical(p1, p4), "permutation null is core-count invariant")
check(abs(mean(p1) - 0.5) < 0.05,
      sprintf("permutation null centres near the 0.5 chance level (mean %.4f)", mean(p1)))

cat("\n3. Empirical p-value calculus\n")
check(empirical_p(1e9, n1) == 1 / (1 + length(n1)),
      "an observed value above every null draw gives the floor, not 0")
check(empirical_p(1e9, n1) > 0, "p-value is never exactly 0")
check(empirical_p(-1e9, n1) == 1, "an observed value below every draw gives p = 1")
check(is.na(empirical_p(0.5, numeric(0))), "an empty null yields NA, not a fabricated p")
mid <- empirical_p(median(n1), n1)
check(mid > 0.4 && mid < 0.6,
      sprintf("the null's own median scores near p = 0.5 (got %.3f)", mid))
note("p floor at 600 draws = ", signif(1 / 601, 4),
     "; at 100,000 draws = ", signif(1 / 100001, 4))

cat("\n4. derive_seed\n")
s_a <- derive_seed(20261111, "GSE221521", "randnull", 200L, "euclidean")
s_b <- derive_seed(20261111, "GSE221521", "randnull", 200L, "euclidean")
s_c <- derive_seed(20261111, "GSE221521", "randnull", 500L, "euclidean")
check(identical(s_a, s_b), "derive_seed is deterministic")
check(!identical(s_a, s_c), "derive_seed distinguishes different keys")
check(is.integer(s_a) && s_a > 0 && s_a <= .Machine$integer.max,
      sprintf("derive_seed returns a valid positive integer seed (%d)", s_a))
keys <- expand.grid(co = ALL_COHORTS, k = c("randnull", "cvnull", "xcohort"),
                    L = c(50L, 100L, 200L, 500L), stringsAsFactors = FALSE)
seeds <- mapply(function(a, b, l) derive_seed(20261111, a, b, l, "euclidean"),
                keys$co, keys$k, keys$L)
check(length(unique(seeds)) == length(seeds),
      sprintf("no seed collisions across the %d keys actually used", length(seeds)))
check(all(vapply(seeds, function(s) s > 0 && s <= .Machine$integer.max, logical(1))),
      "every derived seed is in range (guards the FNV overflow bug that was fixed)")

cat("\n5. Signature extraction\n")
de <- data.frame(gene = paste0("g", seq_len(G)),
                 log2FC = rnorm(G), pvalue = runif(G, 0.2, 1),
                 padj = runif(G, 0.2, 1), stringsAsFactors = FALSE)
# Exactly 5 significant genes. (An earlier version of this test used
# padj = runif(G), which independently produced ~15 genes below 0.05 by chance,
# so the "undersized set" case was never actually exercised.)
de$pvalue[1:5] <- 1e-9; de$padj[1:5] <- 1e-7
ex <- extract_signatures(de, c(50L, 100L, 1000L), uni, alpha = 0.05,
                         min_full_set = 10L)
check(length(ex$signatures$top50) == 50L, "top50 has exactly 50 genes")
check(length(ex$signatures$top100) == 100L, "top100 has exactly 100 genes")
check(is.null(ex$signatures$top1000), "N larger than the universe is not produced")
check(grepl("^skipped", ex$notes$top1000), "oversized N is recorded as skipped with a reason")
check(is.null(ex$signatures[["full_padj0.05"]]),
      "a 5-gene significant set is NOT used (below the 10-gene minimum)")
check(grepl("not substituted", ex$notes[["full_padj0.05"]]),
      "the undersized significant set is recorded and explicitly not substituted")
de_big <- de; de_big$padj[1:40] <- 1e-7; de_big$pvalue[1:40] <- 1e-9
ex_big <- extract_signatures(de_big, c(50L), uni, alpha = 0.05, min_full_set = 10L)
check(length(ex_big$signatures[["full_padj0.05"]]) == 40L,
      "a 40-gene significant set IS used, with exactly 40 genes")
ex2 <- extract_signatures(de[sample(nrow(de)), ], c(50L), uni)
check(identical(ex$signatures$top50, ex2$signatures$top50),
      "signature extraction is invariant to input row order (deterministic tie-breaks)")
check(ex$accounting$n_eligible == G, "accounting reports the eligible gene count")

cat("\n6. Shared cohort loader: schema + numeric cross-check vs committed Stage 2\n")
acc <- "GSE154881"      # Stage 3 showed this cohort needs 0 symbol renames
harm0 <- load_harmonisation_map()
uni2 <- stage2_gene_universe(acc, harm = harm0)
co <- load_cohort(acc, harm = harm0, gene_subset = uni2)
note("Stage 2 gene universe for ", acc, ": ", length(uni2), " genes")
check(all(c("logmat", "zmat", "labels", "samples") %in% names(co)),
      "load_cohort returns the expected fields")
check(ncol(co$logmat) == length(co$samples), "matrix columns match the sample list")
check(identical(levels(co$labels), c("Control", "T2D")),
      "Control is the reference level of the label factor")
check(co$n_case + co$n_ctrl == length(co$samples), "group sizes sum to the sample count")
check(all(abs(rowMeans(co$zmat)) < 1e-8 |
            rownames(co$zmat) %in% co$zero_variance_genes),
      "z-scored rows are mean-centred (except zero-variance rows)")
check(co$tissue == "whole_blood", "GSE154881 is labelled whole blood")
check(load_cohort("GSE185011")$tissue == "PBMC",
      "GSE185011 is labelled PBMC, not whole blood")

ref_f <- file.path("results/revised/differential_expression",
                   sprintf("%s__welch_t__unadj.csv.gz", acc))
if (file.exists(ref_f)) {
  ref <- read.csv(ref_f, stringsAsFactors = FALSE)
  case <- co$samples[co$labels == "T2D"]; ctrl <- co$samples[co$labels == "Control"]
  lfc <- rowMeans(co$logmat[, case, drop = FALSE]) -
         rowMeans(co$logmat[, ctrl, drop = FALSE])
  j <- merge(data.frame(gene = names(lfc), lfc_lib = as.numeric(lfc),
                        stringsAsFactors = FALSE),
             ref[, c("gene", "log2FC")], by = "gene")
  r <- cor(j$lfc_lib, j$log2FC)
  dmax <- max(abs(j$lfc_lib - j$log2FC))
  note("n genes compared = ", nrow(j), ", Pearson r = ", signif(r, 7),
       ", max abs deviation = ", signif(dmax, 4))
  # Exactness here is the point. Stage 2 computes median-of-ratios size factors
  # AFTER applying its gene filter. Passing that same universe to load_cohort
  # reproduces its normalisation bit-for-bit, so the expression object Stage 5
  # scores is identical to the one that produced the signatures. Without the
  # subset the two agree only to r = 0.9996 with up to 0.26 log2 units of
  # deviation on individual genes, which is why Stage 5 always passes the
  # universe.
  check(dmax < 1e-8,
        sprintf("loader reproduces committed Stage 2 log2FC EXACTLY when given Stage 2's own gene universe (max dev %.2e)", dmax))
  check(r > 0.999999, sprintf("correlation with committed log2FC is 1 (r = %.8f)", r))
} else {
  note("committed Stage 2 Welch output not found; numeric cross-check skipped")
}

cat("\n7. Gene-identifier harmonisation\n")
harm <- load_harmonisation_map()
check(length(harm$map) > 500,
      sprintf("harmonisation map loaded (%d resolved symbols)", length(harm$map)))
check(!any(names(harm$map) %in% harm$ambiguous),
      "ambiguous symbols are excluded from the applied map")
mm <- matrix(1:6, nrow = 3, dimnames = list(c("H2AFY", "EPHA2", "SARS"), c("a", "b")))
hr <- harmonise_matrix(mm, harm)
check("MACROH2A1" %in% rownames(hr$matrix),
      "H2AFY is renamed to MACROH2A1 (HGNC prev_symbol)")
check("SARS1" %in% rownames(hr$matrix), "SARS is renamed to SARS1")
check("EPHA2" %in% rownames(hr$matrix), "a current symbol is left unchanged")
check(hr$n_renamed == 2L, "the rename count is reported correctly")
mm2 <- matrix(1:8, nrow = 4,
              dimnames = list(c("H2AFY", "MACROH2A1", "EPHA2", "SARS"), c("a", "b")))
hr2 <- harmonise_matrix(mm2, harm)
check(hr2$n_collisions_not_merged == 1L &&
        identical(hr2$collisions, "H2AFY->MACROH2A1"),
      "a vintage collision (both H2AFY and MACROH2A1 present) is detected and named")
# Collisions must NOT be merged. Both names present in one cohort is evidence
# that that cohort's quantification treated them as separate features; summing
# them on the strength of an HGNC alias would silently alter measured values.
# Real examples this guards against: TTLL11-IT1 into TTLL11 (intronic transcript
# into host gene) and USP12-AS2 into USP12-AS1 (two distinct antisense RNAs).
check(hr2$matrix["MACROH2A1", "a"] == mm2["MACROH2A1", "a"],
      "a collided CURRENT symbol keeps its own values (not summed)")
check("H2AFY" %in% rownames(hr2$matrix) &&
        hr2$matrix["H2AFY", "a"] == mm2["H2AFY", "a"],
      "a collided DEPRECATED symbol is left untouched under its own name")
check(nrow(hr2$matrix) == nrow(mm2),
      "no rows are lost or combined when a collision occurs")
check(hr2$n_renamed == 1L,
      "the non-colliding rename (SARS->SARS1) still happens alongside a collision")

# -- the same rule must govern DE-TABLE gene names ----------------------------
# A DE table carries one row per gene of the cohort's own quantification, so it
# contains exactly the same collided pairs as the matrix. Renaming a vector of
# gene names must therefore use the identical collision rule, or the DE table
# and the matrix end up in two different namespaces: the deprecated name would
# become a duplicate of the current one, de-duplication would drop one of the
# two rows, and the survivor could carry the other gene's statistics.
#
# This was a real defect, not a hypothetical. nested_cv.R's --validate-full-fit
# check caught it: the in-fold DE mirror disagreed with committed Stage 2 output
# by up to 0.35 in p-value for GSE221521 (10 collided pairs) while GSE114192
# (2 pairs, neither in the retained gene set) agreed to 5.6e-16.
gv <- c("H2AFY", "MACROH2A1", "EPHA2", "SARS")
nv <- harmonise_names(gv, harm)
check(!any(duplicated(nv)),
      "harmonise_names never produces a duplicate gene name from a collision")
check(identical(as.character(nv), c("H2AFY", "MACROH2A1", "EPHA2", "SARS1")),
      "harmonise_names: collided pair untouched, non-colliding symbol renamed")
check(attr(nv, "n_renamed") == 1L &&
        attr(nv, "n_collisions_not_renamed") == 1L,
      "harmonise_names reports rename and collision counts")
check(identical(as.character(harmonise_names(rownames(mm2), harm)),
                rownames(hr2$matrix)),
      "harmonise_names and harmonise_matrix agree on the same input")
# A deprecated symbol whose current counterpart is ABSENT is still renamed --
# the collision rule must not block legitimate harmonisation.
check(identical(as.character(harmonise_names(c("H2AFY", "EPHA2"), harm)),
                c("MACROH2A1", "EPHA2")),
      "a deprecated symbol is renamed when its counterpart is absent")

cat("\n", strrep("=", 76), "\n", sep = "")
if (length(failures)) {
  cat("FAILED (", length(failures), "):\n", sep = "")
  for (f in failures) cat("  - ", f, "\n", sep = "")
  quit(status = 1L)
}
cat("All Stage 5 pipeline tests passed.\n")
quit(status = 0L)
