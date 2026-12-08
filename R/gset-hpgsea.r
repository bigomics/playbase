##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

## ----------------------------------------------------------------------
## Fast pre-ranked GSEA using the 'hpgsea' package
## ----------------------------------------------------------------------
## 'hpgsea' (https://github.com/pnnl/hpgsea) is a high-performance
## implementation of pre-ranked GSEA. Measured on 7000 gene sets of
## 15-400 genes over 15000 ranked genes, 10000 permutations take
## ~0.11 s against ~3.3 s for fgsea::fgseaSimple at the same permutation
## count, i.e. about 30x faster. Even at hpgsea's own default of 1e6
## permutations (~4.3 s) it is still faster than fgsea's analytic mode,
## which runs no permutations at all (~1.0 s).
##
## Two differences from fgsea matter when choosing between the two:
##
##   1. hpgsea's ES is the *area under* the running-sum curve, whereas
##      fgsea's ES is the *maximum deviation* of that curve. On the
##      simulated benchmark above the two correlate at r ~ 0.83 for ES
##      and r ~ 0.85 for NES, so the methods agree on the broad picture
##      but are not interchangeable set by set.
##   2. hpgsea does not report a leading edge, so no "LEADING GENES"
##      column is produced for this method.
##
## Because (1) and (2) are a real behaviour change, hpgsea has replaced
## fgsea as the pre-ranked GSEA method in the gene set pipeline, and
## "fgsea" is kept only as an alias that maps to "hpgsea". Callers that
## need a leading edge still call fgsea directly (see R/pgx-mofa.R,
## R/pgx-wordcloud.R and R/pgx-signature.R), which is why 'fgsea' stays
## in DESCRIPTION Imports.

## Is the hpgsea package available?
hp.available <- function() {
  requireNamespace("hpgsea", quietly = TRUE)
}

## Pre-ranked GSEA with hpgsea. Returns a data.frame with the column
## names used by the fgsea results elsewhere in playbase: pathway, size,
## ES, NES, pval, padj. Note that there is no leading edge column.
#'
#' Fast pre-ranked gene set enrichment analysis using the hpgsea package.
#'
#' This is a much faster alternative to fgsea for pre-ranked gene set
#' enrichment analysis. Note that the two are not interchangeable: hpgsea's
#' enrichment score is the area under the running-sum curve rather than its
#' maximum deviation, and hpgsea does not report a leading edge.
#'
#' @param pathways Named list of gene sets, or a gene set matrix.
#' @param stats Named numeric vector of gene-level statistics.
#' @param nperm Number of permutations (integer).
#' @param nthreads Number of threads; 0 uses detectCores()-2. Only used when
#'   the installed hpgsea version supports it.
#' @param min.size Minimum gene set size. hpgsea requires >= 2.
#' @param max.size Maximum gene set size.
#' @param alpha Exponent applied to the gene-level statistics; 0 gives
#'   equal weight to all genes in a set.
#' @param alternative One of "two.sided", "less", "greater".
#'
#' @return A data.frame with columns pathway, size, ES, NES, pval and padj.
#'
#' @export
hp.gsea <- function(pathways,
                    stats,
                    nperm = 10000,
                    nthreads = 1,
                    min.size = 2,
                    max.size = Inf,
                    alpha = 1,
                    alternative = c("two.sided", "less", "greater")) {
  alternative <- match.arg(alternative)
  if (!hp.available()) {
    stop(
      "[hp.gsea] package 'hpgsea' is not installed. Install it with:\n",
      "  remotes::install_github('pnnl/hpgsea')"
    )
  }

  if (is.matrix(pathways) || methods::is(pathways, "sparseMatrix")) {
    pathways <- mat2gmt(pathways)
  }
  pathways <- lapply(pathways, as.character)
  pathways <- pathways[vapply(pathways, length, integer(1)) > 0L]
  if (length(pathways) == 0L) {
    stop("[hp.gsea] FATAL : no gene sets to test")
  }

  stats <- stats[!is.na(stats)]
  if (length(stats) == 0L) {
    stop("[hp.gsea] FATAL : no gene-level statistics")
  }

  ## hpgsea's interface has changed between versions (e.g. 'nthreads'
  ## was added upstream), so only pass arguments that the installed
  ## version actually accepts.
  call.args <- list(
    stats = stats,
    gene_sets = pathways,
    nperm = as.integer(nperm),
    min_size = as.integer(min.size),
    max_size = max.size,
    alpha = alpha,
    alternative = alternative,
    nthreads = as.integer(nthreads),
    sort = FALSE
  )
  supported <- names(formals(hpgsea::hpgsea))
  call.args <- call.args[names(call.args) %in% supported]

  res <- do.call(hpgsea::hpgsea, call.args)

  out <- data.frame(
    pathway = res$set,
    size = res$set_size,
    ES = res$ES,
    NES = res$NES,
    pval = res$p_value,
    padj = res$adj_p_value,
    stringsAsFactors = FALSE
  )
  rownames(out) <- out$pathway
  out
}