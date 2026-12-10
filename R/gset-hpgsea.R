##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

## =============================================================================
## Internal adapter: hpGSEA behind the fGSEA result format
## =============================================================================
##
## The "fgsea" gene-set method of playbase keeps its name, its result slot
## and its fGSEA-style columns for callers, but is computed with the much
## faster hpgsea engine (issue #574). This file is the only place where the
## engine is called. Every result is shaped like an fgsea()/fgseaSimple()
## data.frame so that existing consumers keep working:
##
##   pathway      character; gene set name
##   pval, padj   permutation p-value and Benjamini-Hochberg adjusted p-value
##   ES           enrichment score
##   NES          normalized enrichment score (signed)
##   size         number of ranked genes of the set (integer)
##   leadingEdge  list-column; see below
##   stat         (fgseaSimple() call sites only) equal to NES
##
## What must stay identical, and how hpgsea compares with fgsea:
##
## - NES keeps its sign and meaning: the ES divided by the mean absolute
##   permuted ES of the same sign, so |NES| > 1 is enrichment beyond the
##   null and a negative NES is an enrichment towards the bottom of the
##   ranked list. Every sign-based consumer is unchanged.
## - ES is the area under the running enrichment sum, not the most extreme
##   value of the running sum as in fgsea. Its sign is the same but its
##   magnitude and scale differ from fgsea ES. No playbase consumer uses
##   the ES value itself (the tables keep NES as score).
## - leadingEdge is NOT produced by hpgsea. The adapter restores the
##   column as an empty list-column (character(0) per set) so that the
##   tables and indices built from it keep their columns. Consumers either
##   drop the column (signature connectivity) or never use it (word cloud,
##   MOFA), so the "LEADING GENES" column of the gene-set meta results is
##   now empty for the fgsea method. The classic GSEA methods (gsea.permPH,
##   gsea.permGS) still compute their leading edge genes as before.
## - hpgsea resolves its permutation p-value in steps of
##   1/(n_same_sign + 1), so p-values sit on a coarse grid and sets with no
##   signal report 1. padj is BH, exactly as fgsea.
## - The permutation is random (as with fgsea): NES and p-values vary a
##   little between runs. The adapter restores the caller's .Random.seed
##   around the engine call, so the caller's stream continues exactly where
##   it was and jitter, clustering and the rest of the computation stay
##   reproducible (hpgsea seeds internally, so its permutations are not
##   reproducible from the caller's seed). Results are ordered by p-value
##   (stable), which keeps every list of gene sets in non-decreasing
##   p-value order.
##
## Translation of the previous fgsea arguments:
##
##   fgseaSimple(gmt, rnk, nperm = N, minSize = a, maxSize = b)
##     -> pgx.gseaEnrichment(gmt, rnk, nperm = N, min_size = a, max_size = b)
##   fgseaSimple(gmt, rnk, nperm = N, scoreType = "pos", BPPARAM = .)
##     -> pgx.gseaEnrichment(gmt, rnk, nperm = N, alternative = "greater")
##   fgsea(gmt, rnk, nperm = N)
##     -> pgx.gseaEnrichment(gmt, rnk, nperm = N)
##
## Only the gene sets that the engine can score are returned. A set that
## cannot be tested (no ranked genes, fewer than max(2, min_size) ranked
## genes, more than max_size ranked genes, or fewer than two ranked genes
## outside the set to permute from) is absent from the result, as fgsea
## drops its minSize/maxSize sets. It stays a row with an NA pval in the
## gene-set meta table (see R/gset-meta.r), and mofa.compute_enrichment()
## only keeps the sets tested in every factor. When no set can be scored
## the adapter returns the empty result, not NULL.
##
## Limitations of the engine, made visible where they change the result:
##
## - min_size: the engine cannot score a set of one gene, so the effective
##   lower bound is 2 whatever min_size asks. A lower request warns and is
##   raised, and reports the single-gene sets that are therefore dropped.
## - engine failure (or an engine result the adapter cannot read): the
##   adapter returns the empty result and warns, so "the engine failed" is
##   never silent. Callers that cannot tell it apart from "nothing
##   enriched" themselves combine it with the condition (see
##   drugs.moaEnrichment and mofa.compute_enrichment).

#' @title Permutation count of the internal hpGSEA engine
#' @noRd
HPGSEA.NPERM <- 100000L

#' @title Permutation count for the internal hpGSEA engine
#' @description Call sites keep their fgsea permutation counts (1,000 to
#'   10,000), which resolve the same smallest p-value as hpgsea's default
#'   of 100,000; counts are capped at HPGSEA.NPERM. Zero keeps its hpgsea
#'   meaning (ES only, no NES/p-value).
#' @noRd
hpgsea.nperm <- function(nperm = HPGSEA.NPERM) {
  nperm <- suppressWarnings(as.integer(nperm[1]))
  if (length(nperm) == 0 || is.na(nperm) || nperm < 0) nperm <- HPGSEA.NPERM
  if (nperm == 0) return(0L)
  max(1L, min(nperm, HPGSEA.NPERM))
}

#' @title Run the hpGSEA engine with an fgsea-like interface
#'
#' @description Internal adapter used for every "fgsea" gene-set computation
#'   of playbase; see the notes at the top of R/gset-hpgsea.R.
#'
#' @param gene_sets Named list of gene sets (character vectors).
#' @param stats Named numeric vector of gene-level statistics.
#' @param nperm Number of permutations, see \code{\link{hpgsea.nperm}}.
#' @param min_size Requested minimum number of ranked genes of a tested set.
#'   The engine cannot score a set of one gene, so values below 2 are raised
#'   to 2; when that drops ranked single-gene sets, a warning names them.
#' @param max_size Maximum number of ranked genes of a tested set.
#' @param alternative One of \code{"two.sided"} or \code{"greater"}.
#' @param stat_column Add the \code{stat} column of fgseaSimple().
#'
#' @return A data.frame with the fgsea columns, one row per gene set the
#'   engine scored, ordered by p-value. Gene sets the engine cannot score
#'   are absent (no NA rows), and no set can be scored gives a 0-row
#'   data.frame with the same columns. An engine failure also gives the
#'   0-row data.frame, with a warning; nothing enriched is a 0-or-more-row
#'   data.frame and no warning. With nperm = 0 the engine computes ES only,
#'   so pval, padj and NES are NA.
#'
#' @noRd
pgx.gseaEnrichment <- function(gene_sets,
                               stats,
                               nperm = HPGSEA.NPERM,
                               min_size = 2L,
                               max_size = Inf,
                               alternative = c("two.sided", "greater"),
                               stat_column = TRUE) {
  alternative <- match.arg(alternative)
  nperm <- hpgsea.nperm(nperm)

  if (is.null(gene_sets) || length(gene_sets) == 0) return(.hpgsea.emptyResult(stat_column))
  if (is.null(stats) || length(stats) < 1) return(.hpgsea.emptyResult(stat_column))

  ## hpgsea needs a numeric vector with unique, non-missing names
  stats <- .hpgsea.stats(stats)
  if (length(stats) == 0) return(.hpgsea.emptyResult(stat_column))

  ## hpgsea needs a named list of character vectors
  gene_sets <- lapply(gene_sets, function(g) {
    g <- as.character(unlist(g))
    unique(g[!is.na(g)])
  })
  gnames <- names(gene_sets)
  if (is.null(gnames)) gnames <- paste0("set", seq_along(gene_sets))
  keep <- !is.na(gnames)
  gene_sets <- gene_sets[keep]
  names(gene_sets) <- make.unique(as.character(gnames[keep]))
  if (length(gene_sets) == 0) return(.hpgsea.emptyResult(stat_column))
  gnames <- names(gene_sets)

  ## size = genes of the set that are ranked (fgsea's size column)
  size <- stats::setNames(
    vapply(gene_sets, function(g) sum(g %in% names(stats)), integer(1)),
    gnames
  )
  n_ranked <- length(stats)
  min_size0 <- .hpgsea.minSize(as.integer(min_size), gnames, size)
  max_size0 <- if (is.null(max_size) || !is.finite(max_size)) Inf else as.integer(max_size)

  ## test only the sets hpgsea can permute: the requested sizes and at
  ## least two ranked genes outside the set to draw the permutation from
  testable <- size >= min_size0 & size <= max_size0 & (n_ranked - size) >= 2

  out <- .hpgsea.emptyResult(stat_column)
  if (any(testable)) {
    ## hpgsea seeds the RNG internally: snapshot the caller's stream now
    ## and put it back after the call, so a caller keeps exactly the seed
    ## it had, whether or not one existed before the call
    seed.env <- .hpgsea.rngEnv()
    rng0 <- if (exists(".Random.seed", envir = seed.env, inherits = FALSE)) {
      get(".Random.seed", envir = seed.env)
    } else {
      NULL
    }
    ## an engine failure must not look like "nothing enriched": turn it
    ## into the empty result and say so. (An engine that fails inside a
    ## parallel worker can only report it as a warning, which is left
    ## alone here; the caller still sees it.)
    res <- tryCatch(
      .hpgsea.run(
        stats,
        gene_sets = gene_sets[testable],
        nperm = nperm,
        min_size = min_size0,
        max_size = max_size0,
        alternative = alternative
      ),
      error = function(e) .hpgsea.failed(e)
    )
    ## restore the caller's RNG stream (and remove the seed the engine
    ## created when the caller had none)
    if (is.null(rng0)) {
      if (exists(".Random.seed", envir = seed.env, inherits = FALSE)) {
        rm(".Random.seed", envir = seed.env)
      }
    } else {
      assign(".Random.seed", rng0, envir = seed.env)
    }
    ok <- is.data.frame(res) && nrow(res) > 0 && all(c("set", "ES") %in% colnames(res))
    if (ok) {
      ## nperm = 0 gives ES only (no NES/p-value): keep those columns NA
      if (!"p_value" %in% colnames(res)) res[["p_value"]] <- NA_real_
      if (!"adj_p_value" %in% colnames(res)) res[["adj_p_value"]] <- NA_real_
      if (!"NES" %in% colnames(res)) res[["NES"]] <- NA_real_
      out <- data.frame(
        pathway = as.character(res$set),
        pval = as.numeric(res$p_value),
        padj = as.numeric(res$adj_p_value),
        ES = as.numeric(res$ES),
        NES = as.numeric(res$NES),
        size = as.integer(size[as.character(res$set)]),
        stringsAsFactors = FALSE
      )
      out[["leadingEdge"]] <- rep(list(character(0)), nrow(out))
      if (stat_column) out[["stat"]] <- out$NES
      out <- out[, .hpgsea.columns(stat_column), drop = FALSE]
    } else if (!inherits(res, "hpgsea-failure")) {
      .hpgsea.failed(simpleError("unreadable result table from the engine"))
    }
  }

  out <- out[order(out$pval, method = "radix", na.last = TRUE), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @title Engine lower bound for the gene-set size
#' @description The engine cannot score a set of one gene, so a min_size
#'   below 2 is raised. When that drops ranked single-gene sets a warning
#'   names them: otherwise a caller asking for min_size = 1 cannot tell that
#'   they are gone. No set dropped, no warning.
#' @noRd
.hpgsea.minSize <- function(min_size, gnames, size) {
  min_size <- if (length(min_size) == 0 || is.na(min_size)) 2L else min_size
  if (min_size >= 2L) return(min_size)
  ## nothing is dropped when no ranked set has a single gene: no warning
  singles <- names(size)[size == 1L]
  if (length(singles) > 0) {
    warning(
      "[pgx.gseaEnrichment] min_size=", min_size, " is raised to 2: the ",
      "hpgsea engine cannot score single-gene gene sets; ",
      length(singles), " ranked single-gene gene set(s) are dropped: ",
      paste(utils::head(singles, 10), collapse = ", "),
      if (length(singles) > 10) ", ..." else "",
      call. = FALSE
    )
  }
  2L
}

#' @title Environment holding the caller's RNG stream
#' @description set.seed() (and hence the engine, which seeds internally)
#'   stores .Random.seed in .GlobalEnv, so the caller's stream lives there.
#' @noRd
.hpgsea.rngEnv <- function() globalenv()

#' @title Call the hpGSEA engine
#' @description The one call into the engine, looked up at call time (not
#'   bound when the package is loaded), so that the engine stays optional at
#'   load time and a test can replace it.
#' @noRd
.hpgsea.run <- function(...) hpgsea::hpgsea(...)

#' @title Failed engine call of pgx.gseaEnrichment
#' @description Signals the empty result with a warning so that a failed
#'   engine cannot be mistaken for "nothing enriched": it returns a value
#'   with the class "hpgsea-failure", which tryCatch(error=) reveals.
#' @noRd
.hpgsea.failed <- function(cond) {
  warning(
    "[pgx.gseaEnrichment] hpGSEA engine failed, returning an empty result: ",
    conditionMessage(cond),
    call. = FALSE
  )
  structure(list(), class = "hpgsea-failure")
}

#' @title Column names of an hpgsea-to-fgsea result
#' @noRd
.hpgsea.columns <- function(stat_column = TRUE) {
  cols <- c("pathway", "pval", "padj", "ES", "NES", "size", "leadingEdge")
  if (stat_column) cols <- c(cols, "stat")
  cols
}

#' @title Empty hpgsea-to-fgsea result table
#' @noRd
.hpgsea.emptyResult <- function(stat_column = TRUE) {
  out <- .hpgsea.columns(stat_column)
  out <- data.frame(
    pathway = character(0),
    pval = numeric(0),
    padj = numeric(0),
    ES = numeric(0),
    NES = numeric(0),
    size = integer(0),
    stringsAsFactors = FALSE
  )
  out[["leadingEdge"]] <- I(list())
  if (stat_column) out[["stat"]] <- numeric(0)
  out[, .hpgsea.columns(stat_column), drop = FALSE]
}

#' @title Named statistics vector for hpgsea
#' @description Drops missing values and empty names, and keeps the first
#'   entry of a duplicated gene name (as the \code{!duplicated()} handling
#'   elsewhere in playbase does), as hpgsea requires unique names.
#' @noRd
.hpgsea.stats <- function(stats) {
  if (is.null(names(stats))) return(stats[0]) ## unranked input: nothing to score
  names(stats) <- as.character(names(stats))
  keep <- !is.na(stats) & !is.na(names(stats)) & names(stats) != ""
  stats <- stats[keep]
  if (length(stats) == 0) return(stats)
  if (any(duplicated(names(stats)))) {
    nm <- names(stats)
    val <- stats
    dup <- duplicated(nm) | duplicated(nm, fromLast = TRUE)
    ## keep one entry per duplicated gene name
    keep <- !(dup & duplicated(nm))
    stats <- val[keep]
    names(stats) <- nm[keep]
  }
  stats
}
