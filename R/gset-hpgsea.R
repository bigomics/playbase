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
##   little between runs. The adapter neither consumes nor reseeds the
##   caller's RNG stream (hpgsea uses dqrng internally), so jitter,
##   clustering and the rest of the computation stay reproducible. Results
##   are ordered by p-value (stable), which keeps every list of gene sets
##   in non-decreasing p-value order.
##
## Translation of the previous fgsea arguments:
##
##   fgseaSimple(gmt, rnk, nperm = N, minSize = a, maxSize = b)
##     -> hpgsea(rnk, gmt, nperm = N, min_size = a, max_size = b)
##   fgseaSimple(gmt, rnk, nperm = N, scoreType = "pos", BPPARAM = .)
##     -> hpgsea(rnk, gmt, nperm = N, alternative = "greater")
##   fgsea(gmt, rnk, nperm = N)
##     -> hpgsea(rnk, gmt, nperm = N)
##
## Only the gene sets that hpgsea can score are returned. A set that
## cannot be tested (no ranked genes, fewer than two ranked genes outside
## the set to permute from, or outside min_size/max_size) is simply absent
## from the result, as fgsea drops its minSize/maxSize sets. The callers
## here match on the pathway column (or do not need every set). When no set
## can be scored the adapter returns the empty result, not NULL.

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
#' @param min_size Minimum number of ranked genes of a tested set.
#' @param max_size Maximum number of ranked genes of a tested set.
#' @param alternative One of \code{"two.sided"} or \code{"greater"}.
#' @param stat_column Add the \code{stat} column of fgseaSimple().
#'
#' @return A data.frame with the fgsea columns, one row per input gene set,
#'   ordered by p-value. Untested sets are NA rows.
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
  min_size0 <- max(2L, as.integer(min_size))
  max_size0 <- if (is.null(max_size) || !is.finite(max_size)) Inf else as.integer(max_size)

  ## test only the sets hpgsea can permute: the requested sizes and at
  ## least two ranked genes outside the set to draw the permutation from
  testable <- size >= min_size0 & size <= max_size0 & (n_ranked - size) >= 2

  out <- .hpgsea.emptyResult(stat_column)
  if (any(testable)) {
    rng0 <- if (exists(".Random.seed", envir = globalenv())) {
      get(".Random.seed", envir = globalenv())
    } else {
      NULL
    }
    res <- tryCatch(
      hpgsea::hpgsea(
        stats,
        gene_sets = gene_sets[testable],
        nperm = nperm,
        min_size = min_size0,
        max_size = max_size0,
        alternative = alternative
      ),
      error = function(e) NULL
    )
    ## hpgsea permutes with dqrng: keep the caller's RNG stream untouched
    if (is.null(rng0)) {
      if (exists(".Random.seed", envir = globalenv())) {
        rm(".Random.seed", envir = globalenv())
      }
    } else {
      assign(".Random.seed", rng0, envir = globalenv())
    }
    if (!is.null(res) && is.data.frame(res) && nrow(res) > 0) {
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
    }
  }
  out <- out[order(out$pval, method = "radix", na.last = TRUE), , drop = FALSE]
  rownames(out) <- NULL
  out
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
#' @description Drops missing values and empty names, and folds duplicated
#'   gene names to their largest absolute value (the heuristic used
#'   elsewhere in playbase), as hpgsea requires unique names.
#' @noRd
.hpgsea.stats <- function(stats) {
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
