# =============================================================================
# scripts/lib/cohort_io.R — canonical cohort loading, harmonisation, normalisation
# =============================================================================
# Shared helpers for stages that need a cohort's expression matrix on the same
# footing as the committed Stage 2 differential-expression runs.
#
# NOTE ON DUPLICATION. `scripts/differential_expression/run_de_methods.R` and
# `scripts/deconvolution/run_xcell.R` each carry an equivalent inline copy of the
# matrix reader and the median-of-ratios normaliser. Those two scripts produced
# committed, validated outputs, so they are deliberately NOT refactored to source
# this file: doing so would require re-running them to prove the outputs
# unchanged, for no scientific gain. This file is the canonical implementation for
# new work, and `test_hobotnica_pipeline.R` asserts that its normalisation
# reproduces the committed Stage 2 Welch's results, which is what actually
# matters.
# =============================================================================

PROC_DIR <- "data/processed"
HARMONISATION_MAP <- "results/revised/annotation/symbol_harmonisation_map.csv"
ANNOTATION_TABLE <- "results/revised/annotation/symbol_annotation_v44.csv.gz"

# Cohorts whose GEO-deposited matrices are already on a normalised/relative
# scale; mirrors ALREADY_NORMALISED in 02_meta_analysis_deg.py and the Stage 2
# data-type registry.
ALREADY_NORMALISED <- c("GSE185011", "GSE184050")

# Established decision: GSE185011 is PBMC, not whole blood. It is excluded from
# the whole-blood primary analysis and run only as a labelled sensitivity
# analysis. See docs/decision_reports/gse185011_pbmc_tissue_mismatch.md.
WHOLE_BLOOD_COHORTS <- c("GSE221521", "GSE280402", "GSE154881", "GSE153315",
                         "GSE184050", "GSE181143", "GSE114192")
PBMC_COHORTS <- c("GSE185011")
ALL_COHORTS <- c(WHOLE_BLOOD_COHORTS, PBMC_COHORTS)


#' Read a processed expression matrix deterministically.
#'
#' The header is parsed explicitly because several of these CSVs were written by
#' pandas with an unnamed index column, so the header line has one FEWER field
#' than the data rows. That silently triggers read.table()'s "first column is row
#' names" heuristic and would shift the first sample into the gene-ID position.
read_expr_matrix <- function(acc, proc_dir = PROC_DIR) {
  path <- file.path(proc_dir, paste0(acc, "_expr.csv"))
  if (!file.exists(path)) stop("missing expression matrix: ", path, call. = FALSE)
  hdr <- gsub('^"|"$', "", strsplit(readLines(path, n = 1L), ",")[[1]])
  if (!nzchar(hdr[1])) hdr[1] <- "gene_id"
  raw <- read.csv(path, header = FALSE, skip = 1L, col.names = hdr,
                  check.names = FALSE, stringsAsFactors = FALSE)
  genes <- as.character(raw[[1]])
  m <- as.matrix(raw[, -1, drop = FALSE])
  storage.mode(m) <- "double"
  rownames(m) <- genes
  if (anyNA(m)) {
    stop(sprintf("%d NA cell(s) after parsing %s - refusing a silently corrupted matrix",
                 sum(is.na(m)), path), call. = FALSE)
  }
  if (any(duplicated(genes))) m <- rowsum(m, group = rownames(m), reorder = FALSE)
  m[!is.na(rownames(m)) & rownames(m) != "", , drop = FALSE]
}


#' Read the per-sample metadata and return it aligned to the matrix columns.
read_cohort_meta <- function(acc, proc_dir = PROC_DIR) {
  path <- file.path(proc_dir, paste0(acc, "_meta.csv"))
  if (!file.exists(path)) stop("missing metadata: ", path, call. = FALSE)
  meta <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  names(meta)[1] <- "sample_id"
  rownames(meta) <- meta$sample_id
  meta
}


#' Load the Stage 3 deprecated-symbol -> current-symbol map.
#'
#' Returns a named character vector (old -> new) containing ONLY unambiguous
#' resolutions. Ambiguous and unresolved entries are returned separately so they
#' can be reported rather than silently dropped.
load_harmonisation_map <- function(path = HARMONISATION_MAP) {
  if (!file.exists(path)) {
    stop("missing harmonisation map: ", path,
         " - run scripts/annotation/harmonise_gene_symbols.py first", call. = FALSE)
  }
  h <- read.csv(path, stringsAsFactors = FALSE)
  resolved <- h[h$resolution_status == "resolved" & nzchar(h$current_symbol), ]
  map <- setNames(resolved$current_symbol, resolved$analysed_symbol)
  list(
    map = map,
    ambiguous = h$analysed_symbol[h$resolution_status == "ambiguous"],
    unresolved = h$analysed_symbol[h$resolution_status == "unresolved"]
  )
}


#' Apply identifier harmonisation to a matrix's row names.
#'
#' Established decision: resolve symbol-vintage duplicates before evaluating
#' cross-cohort replication, so that two identifiers for one gene cannot inflate
#' replication. Ensembl-only loci are retained and flagged rather than renamed:
#' Stage 3 established they genuinely have no HGNC symbol (GENCODE itself sets
#' gene_name to the Ensembl ID for unnamed loci), so there is nothing to map them
#' to.
#'
#' COLLISIONS ARE NOT MERGED, and this is a deliberate correction. An earlier
#' version summed the two rows whenever a cohort carried both the deprecated and
#' the current symbol, on the reasoning that they are one locus. Inspecting what
#' that actually merged showed the reasoning does not hold: the pairs included
#' TTLL11-IT1 into TTLL11 (an intronic transcript folded into its host gene),
#' USP12-AS2 into USP12-AS1 and BRWD1-IT2 into BRWD1-AS1 (distinct non-coding
#' transcripts at one locus), and TIAF1 into MYO18A. 16 such pairs occur across
#' these cohorts, 6 of them resolved only through HGNC's `alias_symbol` field
#' rather than `prev_symbol`, and at least one (C9orf47 in GSE185011) reaches a
#' top-500 signature.
#'
#' The presence of BOTH names in one cohort's own matrix is direct evidence that
#' that cohort's quantification treated them as separate features. Summing them
#' would silently alter measured values on the strength of an HGNC alias
#' relationship that need not mean "the same quantified feature". So on a
#' collision the deprecated symbol is left untouched and the pair is recorded.
#' The cost is disclosed: such a gene keeps its old name in that cohort and will
#' not match the current symbol in cross-cohort comparisons.
#' The collision-aware rename rule, for ANY vector of gene identifiers.
#'
#' Factored out because it must be applied identically to a cohort's expression
#' matrix rownames AND to the gene column of every differential-expression table
#' derived from that cohort. Applying it to one but not the other desynchronises
#' the two: a naive rename of a DE table maps both members of a collided pair to
#' the same symbol, after which de-duplication silently drops one of them and
#' mislabels the survivor, while the matrix still carries both under their own
#' names. That mismatch is what made the nested-CV mirror validation fail on
#' GSE221521 (10 collisions, max |dp| = 0.35) while passing on GSE114192
#' (2 collisions, max |dp| = 5.6e-16).
#'
#' Renames old -> current ONLY where the current symbol is not itself already
#' present in `x`. See harmonise_matrix() for why collisions are never merged.
harmonise_names <- function(x, harm = NULL) {
  if (is.null(harm)) harm <- load_harmonisation_map()
  mapped <- x %in% names(harm$map)
  target <- ifelse(mapped, unname(harm$map[x]), x)
  collides <- mapped & (target %in% x) & (target != x)
  out <- x
  renamed <- mapped & !collides
  out[renamed] <- target[renamed]
  attr(out, "n_renamed") <- sum(renamed)
  attr(out, "n_collisions_not_renamed") <- sum(collides)
  attr(out, "collisions") <- if (any(collides))
    paste0(x[collides], "->", target[collides]) else character(0)
  out
}


harmonise_matrix <- function(mat, harm = NULL) {
  if (is.null(harm)) harm <- load_harmonisation_map()
  old <- rownames(mat)
  new <- harmonise_names(old, harm)
  renamed <- attr(new, "n_renamed")
  collides <- attr(new, "n_collisions_not_renamed")
  collision_pairs <- attr(new, "collisions")
  rownames(mat) <- as.character(new)
  # After refusing the collisions there should be no duplicate names left; guard
  # anyway rather than letting a silent duplicate through.
  if (any(duplicated(new))) {
    mat <- rowsum(mat, group = rownames(mat), reorder = FALSE)
  }
  list(
    matrix = mat,
    n_renamed = renamed,
    n_collisions_not_merged = collides,
    collisions = collision_pairs,
    n_ensembl_only = sum(grepl("^ENSG[0-9]+$", rownames(mat))),
    n_ambiguous_present = sum(old %in% harm$ambiguous),
    n_unresolved_present = sum(old %in% harm$unresolved)
  )
}


#' DESeq2-style median-of-ratios size-factor normalisation.
#'
#' Mirrors 02_meta_analysis_deg.py::median_of_ratios_normalise exactly: geometric
#' mean per gene over non-zero values, then the median per-sample ratio.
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


#' Normalise a cohort matrix on exactly the same footing as the Stage 2 DE runs.
normalise_for_analysis <- function(mat, acc) {
  e <- if (acc %in% ALREADY_NORMALISED) mat else median_of_ratios(mat)
  log2(e + 1)
}


#' Per-gene z-score across samples.
#'
#' Computed once on the FULL matrix, so it does not depend on which genes a
#' signature later selects and therefore introduces no selection effect.
#' Zero-variance genes are returned as all-zero rows and are excluded from
#' signature eligibility by the caller.
zscore_genes <- function(logmat) {
  mu <- rowMeans(logmat)
  sdv <- apply(logmat, 1, stats::sd)
  z <- sweep(logmat, 1, mu, "-")
  nz <- sdv > 0 & is.finite(sdv)
  z[nz, ] <- sweep(z[nz, , drop = FALSE], 1, sdv[nz], "/")
  z[!nz, ] <- 0
  attr(z, "zero_variance_genes") <- rownames(logmat)[!nz]
  z
}


#' One call that returns everything a downstream analysis needs for a cohort.
#'
#' @param gene_subset optional character vector of (harmonised) gene names. When
#'   supplied, the matrix is restricted to these genes BEFORE normalisation.
#'   This matters and is not cosmetic: median-of-ratios size factors depend on
#'   which genes inform them, so normalising the full ~60k-gene matrix gives
#'   slightly different per-sample scaling than Stage 2, which normalised after
#'   applying its gene filter (measured: Pearson r = 0.9996 but up to 0.26 log2
#'   units of deviation on individual genes). Passing Stage 2's own filtered
#'   universe here makes the expression object scored in Stage 5 identical to the
#'   one that produced the signatures being scored.
load_cohort <- function(acc, proc_dir = PROC_DIR, harm = NULL, gene_subset = NULL) {
  mat <- read_expr_matrix(acc, proc_dir)
  meta <- read_cohort_meta(acc, proc_dir)
  samples <- intersect(colnames(mat), meta$sample_id)
  if (!length(samples)) {
    stop("no overlapping sample IDs between expression and metadata for ", acc,
         call. = FALSE)
  }
  meta <- meta[samples, , drop = FALSE]
  case_ids <- meta$sample_id[meta$diagnosis == "T2D"]
  ctrl_ids <- meta$sample_id[meta$diagnosis == "Control"]
  ordered <- c(case_ids, ctrl_ids)
  mat <- mat[, ordered, drop = FALSE]

  hres <- harmonise_matrix(mat, harm)
  keep_mat <- hres$matrix
  n_subset_missing <- 0L
  if (!is.null(gene_subset)) {
    present <- intersect(gene_subset, rownames(keep_mat))
    n_subset_missing <- length(setdiff(gene_subset, rownames(keep_mat)))
    if (!length(present)) {
      stop("gene_subset has no overlap with the harmonised matrix for ", acc,
           call. = FALSE)
    }
    keep_mat <- keep_mat[present, , drop = FALSE]
  }
  logmat <- normalise_for_analysis(keep_mat, acc)
  z <- zscore_genes(logmat)

  list(
    cohort = acc,
    tissue = if (acc %in% PBMC_COHORTS) "PBMC" else "whole_blood",
    samples = ordered,
    labels = factor(c(rep("T2D", length(case_ids)),
                      rep("Control", length(ctrl_ids))),
                    levels = c("Control", "T2D")),
    n_case = length(case_ids),
    n_ctrl = length(ctrl_ids),
    logmat = logmat,
    zmat = z,
    harmonisation = hres[setdiff(names(hres), "matrix")],
    zero_variance_genes = attr(z, "zero_variance_genes"),
    gene_subset_applied = !is.null(gene_subset),
    n_gene_subset_missing = n_subset_missing
  )
}


#' The gene universe Stage 2 actually tested for a cohort, harmonised.
#'
#' All methods within a cohort share one gene universe by Stage 2's design
#' (`run_de_methods.R` applies a single `filterByExpr` per cohort against the
#' unadjusted design and uses it for every method and both models). Reading it
#' back from the committed outputs - rather than recomputing the filter - keeps
#' Stage 5 anchored to the exact gene set that produced the signatures.
stage2_gene_universe <- function(acc, de_dir = "results/revised/differential_expression",
                                 harm = NULL) {
  if (is.null(harm)) harm <- load_harmonisation_map()
  files <- list.files(de_dir, pattern = paste0("^", acc, "__.*__unadj[.]csv[.]gz$"),
                      full.names = TRUE)
  if (!length(files)) {
    stop("no committed Stage 2 unadjusted DE output for ", acc, call. = FALSE)
  }
  g <- unique(unlist(lapply(files, function(f) {
    d <- read.csv(f, stringsAsFactors = FALSE)
    as.character(harmonise_names(d$gene, harm))
  })))
  sort(unique(g))
}
