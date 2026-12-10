##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

## ==============================================================================
## ============ GSEA ENGINE (hpGSEA behind the "fgsea" interface) ===============
## ==============================================================================
##
## The gene-set method called "fgsea" in playbase, and the result slot named
## "fgsea", are kept for compatibility with callers (the Dashboard app and
## r-service). The engine behind them is hpGSEA, which is several times faster
## than fgsea for the same ranked statistics.
##
## hpGSEA differs from fgsea in the enrichment score: it uses the sum of the
## running sum (Subramanian et al. 2005) instead of its most extreme value, so
## p-values are not comparable with results computed by earlier playbase
## releases. NES keeps the same meaning. hpGSEA does not compute a leading
## edge, so results carry no leadingEdge column.
##
## gset.hpgsea() returns a data.frame with the fgsea column names - pathway,
## pval, padj, ES, NES, size - with a row for every gene set that was given, in
## the order given, so callers can match results onto their own gene-set list.

## hpGSEA requires min_size >= 2, while the calls it replaces used fgsea's
## default minSize = 1. Gene sets smaller than this are not tested: they keep a
## row, with NA results, so callers that match results back onto their own
## gene-set list still find every gene set.
HPGSEA_MIN_SIZE <- 2L

## permutations used when the caller did not ask for a specific number.
## Matches hpGSEA's own default; every call site passes the permutation count
## it used with fgsea.
HPGSEA_NPERM <- 1e6


#' Pre-ranked gene set enrichment with hpGSEA
#'
#' Runs hpGSEA and returns the result in the column layout the "fgsea" gene-set
#' method has always produced, so callers do not need to know which engine ran.
#'
#' @param stats Numeric vector of gene-level statistics, with gene identifiers
#'   as names.
#' @param gmt Named list of gene sets.
#' @param nperm Integer. Number of permutations for the p-values and NES.
#' @param minSize Integer. Minimum number of genes of a set that hpGSEA tests.
#'   Values below 2 are raised to 2, the smallest size hpGSEA accepts.
#' @param maxSize Numeric. Maximum number of genes of a set that hpGSEA tests.
#' @param alternative Character. One of "two.sided", "less" or "greater".
#' @param nthreads Integer. Number of threads for the permutation test.
#'
#' @return A data.frame with the columns \code{pathway}, \code{pval},
#'   \code{padj}, \code{ES}, \code{NES} and \code{size}, in that order, with
#'   one row per element of \code{gmt}, in the order given. Gene sets that
#'   hpGSEA does not test (too few or too many genes, or no genes ranked) have
#'   \code{NA} results and \code{size = 0}. Returns \code{NULL} when hpGSEA ran
#'   at all, or when there was nothing to test.
#'
#' @details hpGSEA computes the enrichment score as the sum of the running sum
#'   rather than its most extreme value, so p-values are not identical to
#'   fgsea's. The NES is normalised the same way and keeps its meaning. hpGSEA
#'   does not report a leading edge, so the returned data.frame has no
#'   \code{leadingEdge} column.
#'
#' @keywords internal
gset.hpgsea <- function(stats, gmt,
                        nperm = HPGSEA_NPERM,
                        minSize = HPGSEA_MIN_SIZE,
                        maxSize = Inf,
                        alternative = "two.sided",
                        nthreads = 1L) {
  if (length(gmt) == 0) return(NULL)

  stats <- stats[!is.na(stats)]
  if (length(stats) < 3L) return(NULL)
  if (anyDuplicated(names(stats))) {
    ## hpGSEA requires unique gene names; fgsea tolerated duplicates
    stats <- stats[!duplicated(names(stats))]
  }
  if (length(stats) < 3L) return(NULL)
  if (anyNA(names(stats))) stats <- stats[!is.na(names(stats))]

  ## hpGSEA errors out when none of the gene sets has enough ranked genes.
  ## That is a normal outcome for a small or badly matched annotation, not a
  ## bug: report "nothing tested" as NULL instead of failing the caller.
  res <- tryCatch(
    hpgsea::hpgsea(
      stats = stats, gene_sets = gmt,
      nperm = as.integer(nperm),
      min_size = max(as.integer(minSize), 2L),
      max_size = maxSize,
      alternative = alternative,
      nthreads = as.integer(nthreads)
    ),
    error = function(e) NULL
  )
  if (is.null(res)) return(NULL)

  out <- data.frame(
    pathway = res$set,
    pval = res$p_value,
    padj = res$adj_p_value,
    ES = res$ES,
    NES = res$NES,
    size = res$set_size,
    stringsAsFactors = FALSE, check.names = FALSE
  )

  ## hpGSEA leaves the gene sets it could not test out of its output. Give them
  ## a row anyway, in the order the gene sets were given: callers match results
  ## onto the gene sets they passed in, so a missing row would silently shift
  ## every later result.
  sel <- match(names(gmt), out$pathway)
  untested <- data.frame(
    pathway = names(gmt)[is.na(sel)],
    pval = NA_real_, padj = NA_real_,
    ES = NA_real_, NES = NA_real_,
    size = 0L,
    stringsAsFactors = FALSE, check.names = FALSE
  )
  out <- rbind(out[!is.na(sel), , drop = FALSE], untested)
  out <- out[order(match(out$pathway, names(gmt))), , drop = FALSE]
  rownames(out) <- NULL
  out
}


#' GSEA with hpGSEA, using fgsea's defaults
#'
#' Replaces \code{fgsea::fgsea()}: same argument names, same result columns.
#'
#' @inheritParams gset.hpgsea
#' @param pathways Named list of gene sets (fgsea's argument name).
#' @param ... Unused; accepted so that calls written for \code{fgsea::fgsea()}
#'   keep working.
#'
#' @return A data.frame as returned by \code{\link{gset.hpgsea}}.
#'
#' @keywords internal
gset.hpgsea_fgsea <- function(pathways, stats, minSize = HPGSEA_MIN_SIZE,
                              maxSize = length(stats) - 1L, ...) {
  gset.hpgsea(stats, pathways,
    nperm = HPGSEA_NPERM,
    minSize = minSize, maxSize = maxSize
  )
}


#' GSEA with hpGSEA, using fgseaSimple's defaults
#'
#' Replaces \code{fgsea::fgseaSimple()}: same argument names, same result
#' columns.
#'
#' @inheritParams gset.hpgsea
#' @param pathways Named list of gene sets (fgsea's argument name).
#' @param nperm Integer. Number of permutations; fgseaSimple has no default.
#' @param scoreType Character. "std" (two-sided) or "pos"/"neg" for a one-sided
#'   test on positive or negative statistics.
#' @param BPPARAM,nproc,gseaParam Unused. hpGSEA parallelises the permutation
#'   test with \code{nthreads} and always weights genes by the absolute value
#'   of the statistic, as fgsea does at \code{gseaParam = 1}.
#'
#' @return A data.frame as returned by \code{\link{gset.hpgsea}}.
#'
#' @keywords internal
gset.hpgsea_fgseaSimple <- function(pathways, stats, nperm = HPGSEA_NPERM,
                                    minSize = HPGSEA_MIN_SIZE,
                                    maxSize = length(stats) - 1L,
                                    scoreType = c("std", "pos", "neg"),
                                    nproc = 0, gseaParam = 1,
                                    BPPARAM = NULL) {
  scoreType <- match.arg(scoreType)
  alternative <- switch(scoreType,
    std = "two.sided",
    pos = "greater",
    neg = "less"
  )
  gset.hpgsea(stats, pathways,
    nperm = nperm, minSize = minSize, maxSize = maxSize,
    alternative = alternative, nthreads = if (nproc > 0) as.integer(nproc) else 1L
  )
}