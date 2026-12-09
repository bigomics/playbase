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
#' @param pathways Named list of gene sets, or a gene set matrix. The names
#'   are required: callers align results back to gene sets by name, so an
#'   unnamed list would yield rows that cannot be matched.
#' @param stats Named numeric vector of gene-level statistics.
#' @param nperm Number of permutations (integer).
#' @param nthreads Thread count. Passed to hpgsea only when the installed
#'   version accepts a `nthreads` argument; otherwise it is dropped and
#'   hpgsea's own default applies.
#' @param min.size Minimum gene set size. hpgsea requires >= 2, so gene sets
#'   of size 1 are never tested. Note that the former fgsea branch used
#'   `minSize = 1`, so size-1 sets are no longer covered.
#' @param max.size Maximum gene set size.
#' @param alpha Exponent applied to the gene-level statistics; 0 gives
#'   equal weight to all genes in a set.
#' @param alternative One of "two.sided", "less", "greater".
#'
#' @return A data.frame with columns pathway, size, ES, NES, pval and padj.
#'   Note that `size` is the number of genes in the set that are present in
#'   `stats`, not the full length of the set.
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

  if (is.matrix(pathways) || inherits(pathways, "Matrix")) {
    pathways <- mat2gmt(pathways)
  } else if (!is.list(pathways)) {
    stop("[hp.gsea] FATAL : 'pathways' must be a list of gene sets or a geneset matrix")
  }
  ## Drop NA members while coercing: as.character(NA) would otherwise become
  ## the literal string "NA" and be treated as a real gene identifier, which
  ## inflates the set size and can match nothing meaningful.
  pathways <- lapply(pathways, function(g) {
    g <- as.character(g)
    g[!is.na(g)]
  })
  ## Callers match results back to gene sets by name. Without names the
  ## lookup silently misses every set and returns all-NA rows, so fail here
  ## instead. mat2gmt() names a matrix from colnames(mat), so an unnamed
  ## matrix lands in the same case.
  if (is.null(names(pathways))) {
    stop("[hp.gsea] FATAL : 'pathways' must be named; results are matched by gene set name")
  }
  pathways <- pathways[vapply(pathways, length, integer(1)) > 0L]
  if (length(pathways) == 0L) {
    stop("[hp.gsea] FATAL : no gene sets to test")
  }

  ## Same reasoning as the 'pathways' guard above: hpgsea matches genes by
  ## name, so an unnamed 'stats' can never match a set member and every set
  ## comes back empty -- which callers read as "nothing significant". Fail
  ## loudly instead of returning that silently.
  if (is.null(names(stats))) {
    stop("[hp.gsea] FATAL : 'stats' must be named; genes are matched by name")
  }
  stats <- stats[!is.na(stats)]
  if (length(stats) == 0L) {
    stop("[hp.gsea] FATAL : no gene-level statistics")
  }

  ## hpgsea's interface has changed between versions (e.g. 'nthreads' is
  ## not present in the version currently on GitHub), so only pass
  ## arguments that the installed version actually accepts.
  call.args <- list(
    stats = stats,
    gene_sets = pathways,
    nperm = as.integer(nperm),
    min_size = as.integer(min.size),
    max_size = max.size,
    alpha = alpha,
    alternative = alternative,
    nthreads = as.integer(nthreads),
    ## 'sort' only orders the *output* by p-value; it does not take part
    ## in the enrichment walk, so the ES/NES/p-values are identical either
    ## way. FALSE keeps rows in gene-set input order, which is what the
    ## callers that match results back by name expect.
    sort = FALSE
  )
  supported <- names(formals(hpgsea::hpgsea))
  ## A '...' in the signature absorbs any argument, so one this version does
  ## not name explicitly is still accepted. Stripping it in that case would
  ## silently discard arguments that change the statistics, so treat every
  ## argument we build as supported and pass them through untouched.
  if ("..." %in% supported) {
    supported <- union(supported, names(call.args))
  }
  dropped <- setdiff(names(call.args), supported)
  ## Only report arguments that change the statistics. 'nthreads' and
  ## 'sort' are performance/ordering only, so dropping them is harmless
  ## and warning about it on every call would just be noise.
  material <- intersect(dropped,
                        c("nperm", "min_size", "max_size", "alpha", "alternative"))
  if (length(material) > 0L) {
    warning("[hp.gsea] the installed hpgsea does not support: ",
            paste(material, collapse = ", "),
            "; hpgsea's own defaults will be used, so results may differ.")
  }
  call.args <- call.args[names(call.args) %in% supported]

  res <- do.call(hpgsea::hpgsea, call.args)

  ## Fail loudly on an incompatible hpgsea version instead of returning a
  ## frame of NAs that downstream code would read as "no significant sets".
  required <- c("set", "set_size", "ES", "NES", "p_value", "adj_p_value")
  missing.fields <- setdiff(required, names(res))
  if (length(missing.fields) > 0L) {
    stop("[hp.gsea] FATAL : hpgsea returned unexpected columns; missing: ",
         paste(missing.fields, collapse = ", "),
         ". The installed hpgsea version may be incompatible.")
  }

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