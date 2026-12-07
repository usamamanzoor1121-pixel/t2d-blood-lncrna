#!/usr/bin/env Rscript
# =============================================================================
# syntax_check.R — two cheap static guards over every R script in the repository
# =============================================================================
# PASS 1 (parse). Several Stage 5 edits were applied programmatically and a
# mangled escape once produced a file that only failed at run time.
#
# PASS 2 (undefined global variables). Parsing cannot see a reference to a
# variable that no longer exists. That is not hypothetical here: factoring the
# gene-symbol rename rule into harmonise_names() removed a local `hit` from
# run_hobotnica.R while one accounting column still read `sum(hit)`. The file
# parsed, the chain launched, and it died 50 minutes in on the second cohort.
#
# Pass 2 wraps each script's top-level code in a function, asks
# codetools::findGlobals() which variables it reads from the enclosing scope,
# and subtracts (a) everything assigned at top level in the script itself,
# (b) everything assigned at top level in anything it source()s, one and two
# levels deep, and (c) every object exported by an attached package. Whatever
# survives is reported. It is a heuristic and can produce a false positive (a
# variable created by something other than a plain top-level assignment), so it
# names the symbol rather than only failing, and the answer is checked by hand.
# Verified to flag the real `sum(hit)` regression above.
#
# Pass 2 needs the analysis packages attached, so it is skipped with a loud
# notice if any is missing rather than silently reporting nothing.
# =============================================================================

files <- c(
  list.files("scripts", pattern = "[.]R$", recursive = TRUE, full.names = TRUE),
  list.files("tests", pattern = "[.]R$", recursive = TRUE, full.names = TRUE)
)
files <- sort(files[!grepl("syntax_check[.]R$", files)])

cat("PASS 1: parse\n")
bad <- character(0)
for (f in files) {
  res <- tryCatch({ invisible(parse(f)); TRUE },
                  error = function(e) conditionMessage(e))
  if (isTRUE(res)) {
    cat(sprintf("  [PASS] %s\n", f))
  } else {
    cat(sprintf("  [FAIL] %s\n         %s\n", f, res))
    bad <- c(bad, f)
  }
}
cat("\n", length(files) - length(bad), " of ", length(files), " R files parse.\n",
    sep = "")
if (length(bad)) quit(status = 1L)

# --- pass 2 ------------------------------------------------------------------
cat("\nPASS 2: undefined global variable references\n")
need <- c("codetools", "Hobotnica", "parallel", "edgeR", "limma", "DESeq2")
have <- vapply(need, function(p)
  suppressWarnings(suppressMessages(requireNamespace(p, quietly = TRUE))),
  logical(1))
if (!all(have)) {
  cat("  [SKIP] pass 2 needs ", paste(need[!have], collapse = ", "),
      "; not attached, so a missing-symbol check would be meaningless\n", sep = "")
  quit(status = 0L)
}
suppressWarnings(suppressMessages(for (p in need) library(p, character.only = TRUE)))

#' Names assigned at top level in `file` (plain assignment, assign(), or a for
#' loop variable), descending only through constructs that do not open a new
#' scope.
top_assigned <- function(file) {
  ex <- tryCatch(parse(file), error = function(e) NULL)
  if (is.null(ex)) return(character(0))
  out <- character(0)
  walk <- function(e) {
    if (!is.call(e)) return(invisible(NULL))
    fn <- as.character(e[[1]])[1]
    if (fn %in% c("<-", "=", "<<-", "assign") && length(e) >= 2) {
      tgt <- e[[2]]
      if (is.name(tgt)) out <<- c(out, as.character(tgt))
      if (is.character(tgt)) out <<- c(out, tgt)
    }
    if (identical(fn, "for") && length(e) >= 2 && is.name(e[[2]]))
      out <<- c(out, as.character(e[[2]]))
    if (fn %in% c("{", "(", "if", "for", "while", "repeat", "invisible",
                  "suppressWarnings", "suppressMessages"))
      for (i in seq_along(e)[-1]) walk(e[[i]])
    invisible(NULL)
  }
  for (i in seq_along(ex)) walk(ex[[i]])
  unique(out)
}

#' Existing paths this file source()s, as literal strings.
sourced <- function(file) {
  ln <- readLines(file, warn = FALSE)
  m <- unlist(regmatches(ln, gregexpr('source[(]"[^"]+"[)]', ln)))
  if (!length(m)) return(character(0))
  p <- sub('^source[(]"', "", sub('"[)]$', "", m))
  p[file.exists(p)]
}

attached <- unlist(lapply(search(), function(s)
  tryCatch(ls(s, all.names = TRUE), error = function(e) character(0))))

suspect <- 0L
for (f in files) {
  wrapped <- eval(call("function", NULL,
                       as.call(c(as.name("{"), as.list(parse(f))))))
  globals <- codetools::findGlobals(wrapped, merge = FALSE)$variables
  s1 <- sourced(f); s2 <- unlist(lapply(s1, sourced))
  defined <- unique(c(top_assigned(f),
                      unlist(lapply(c(s1, s2), top_assigned))))
  left <- setdiff(globals, c(defined, attached, "T", "F", "..."))
  if (length(left)) {
    cat(sprintf("  [SUSPECT] %s: %s\n", f, paste(sort(left), collapse = ", ")))
    suspect <- suspect + length(left)
  } else {
    cat(sprintf("  [OK]      %s\n", f))
  }
}
cat("\n", suspect, " suspect global variable reference(s)\n", sep = "")
if (suspect > 0L) quit(status = 1L)
cat("\nBoth static passes clean.\n")
quit(status = 0L)
