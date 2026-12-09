##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

## ================================================================================
## ===================== FAST WEBSTER GSEA (hpgsea) ===============================
## ================================================================================
##
## Internal gene set enrichment for ranked statistics. The heavy lifting is
## done by the 'hpgsea' package (a fast pre-ranked GSEA implementation). This
## file only adapts and normalises its output so playbase code (and legacy
## 'fgsea' calls) keep receiving the familiar fgsea result columns.
##

#' Run fast pre-ranked GSEA with hpgsea
#'
#' @description Fast wrapper around \code{hpgsea::hpgsea()} that returns a
#'   result data.frame using the classic fgsea column names and ordering,
#'   i.e. \code{pathway}, \code{pval}, \code{padj}, \code{ES}, \code{NES} and
#'   \code{size}, ordered by increasing p-value (rows named by pathway).
#'   This is the internal engine used throughout playbase in place of
#'   \code{fgsea::fgsea()}.
#'
#' @param gene_sets Named list of gene sets (a GMT), each a character vector
#'   of genes (an unnamed vector per element, as produced by
#'   \code{apply(mat, 2, list)}). Genes that are not ranked are ignored.
#' @param stats Numeric vector of ranked statistics named by gene. Missing
#'   and infinite values are dropped before testing.
#' @param nperm Number of permutations. Default 10000.
#' @param min_size,max_size Minimum and maximum gene set size (number of
#'   genes overlapping \code{stats}). By default every gene set with at
#'   least two ranked genes is tested and no upper limit is applied. fgsea
#'   also accepted single-gene sets; hpgsea does not, so those are left
#'   untested.
#' @param seed Integer seed for the permutations. If NULL, a fresh random
#'   seed is drawn from the R RNG, so results follow calls to
#'   \code{set.seed()} (as with fgsea).
#'
#' @return A data.frame with columns \code{pathway}, \code{pval},
#'   \code{padj}, \code{ES}, \code{NES} and \code{size}, or \code{NULL} if
#'   no gene set could be tested. Rows are named by pathway.
#'
#' @noRd
hpgsea.run <- function(gene_sets, stats, nperm = 10000L, min_size = 2L,
                       max_size = Inf, seed = NULL,
                       alternative = "two.sided") {
  ## The implementation takes differently named arguments: callers may have
  ## local variables clashing with the shorter names used here.
  return(hpgsea.run_core(
    gene_sets = gene_sets, stats = stats, nperm = nperm,
    min_size = min_size, max_size = max_size, seed = seed,
    alternative = alternative
  ))
}


## Implementation of hpgsea.run() (see its documentation above).
#'
#' @noRd
hpgsea.run_core <- function(gene_sets, stats, nperm, min_size, max_size,
                            seed, alternative = "two.sided") {
  if (!is.list(gene_sets) || length(gene_sets) == 0 || length(stats) == 0) {
    return(NULL)
  }
  if (base::is.null(names(gene_sets)) || !base::is.numeric(unclass(stats))) {
    stop("[hpgsea.run] gene sets must be named and stats must be numeric")
  }

  ## ranked statistics as a plain double vector with unique gene names.
  ## A single-column matrix (as from some rowMeans computations) takes
  ## its row names.
  rnk <- unclass(stats)
  rnk.names <- base::names(stats)
  if (!base::is.null(base::dim(rnk))) rnk.names <- base::rownames(rnk)
  if (base::is.null(rnk.names)) {
    stop("[hpgsea.run] stats must be named by gene")
  }
  rnk <- base::as.vector(rnk)
  rnk <- as.double(rnk)
  names(rnk) <- rnk.names
  rnk <- rnk[base::which(!is.na(rnk) & !is.nan(rnk) & !is.infinite(rnk))]
  rnk <- rnk[!base::duplicated(names(rnk))]
  if (base::length(rnk) < 3) {
    message("[hpgsea.run] WARNING: not enough ranked statistics")
    return(NULL)
  }
  ## hpgsea reports NA enrichment scores for sets having only zero-valued
  ## genes (as fgsea does). Nudge exact zeros so every set gets a score.
  zeros <- base::which(rnk == 0)
  if (base::length(zeros) > 0) rnk[zeros] <- stats::rnorm(base::length(zeros), sd = 1e-6)

  ## Gene sets become character vectors of ranked genes. Each element may
  ## be a (named) logical/numeric presence vector (as from
  ## apply(mat, 2, list)) or a character vector of gene names.
  genesets <- lapply(gene_sets, function(x) {
    if (base::is.list(x) && base::length(x) == 1) x <- x[[1]]
    if (base::is.logical(x) || base::is.numeric(x)) {
      ## presence vector (as from apply(mat, 2, list)): the genes are
      ## the names, values mark membership
      x <- names(x)[!base::is.na(x) & x != 0]
    } else {
      x <- base::as.character(x)
    }
    base::unique(x[!base::is.na(x) & x %in% names(rnk)])
  })
  keep <- base::vapply(genesets, function(x) base::length(x) > 0, TRUE)
  genesets <- genesets[keep]
  base::names(genesets) <- base::names(gene_sets)[keep]
  if (base::length(genesets) == 0) return(NULL)

  ## hpgsea validates that min_size < n_genes. Drop min_size if the
  ## ranked list is too small to ever hold a set.
  if (min_size >= base::length(rnk)) min_size <- 2L

  ## hpgsea uses its own (dqrng) RNG. Draw a seed from the R RNG so that
  ## playbase results remain reproducible with set.seed() as before.
  if (base::is.null(seed)) seed <- base::sample.int(.Machine$integer.max, 1)
  args <- base::list(
    stats = rnk,
    gene_sets = genesets,
    alpha = 1,
    nperm = nperm,
    min_size = min_size,
    max_size = max_size,
    sort = TRUE,
    alternative = alternative
  )
  ## The call and the mapping of its result are guarded together: a
  ## failure in either (an older hpgsea without some argument, or a
  ## different output schema) returns NULL, as the callers expect, rather
  ## than raising a cryptic error while the result is mapped.
  cols <- c("set", "p_value", "adj_p_value", "ES", "NES", "set_size")
  guarded <- function() {
    ## older hpgsea releases take no seed
    if ("seed" %in% base::names(base::formals(hpgsea::hpgsea))) {
      args$seed <- base::as.integer(seed)
    }
    res <- base::as.data.frame(base::do.call(hpgsea::hpgsea, args))
    ## name an unexpected output schema explicitly: an engine that cannot
    ## be read must not pass for an enrichment run with no results
    missing.cols <- base::setdiff(cols, base::names(res))
    if (base::length(missing.cols) > 0) {
      stop(
        "hpgsea returned no column ", paste(missing.cols, collapse = ", "),
        call. = FALSE
      )
    }
    base::data.frame(
      pathway = base::as.character(res$set),
      pval = base::as.numeric(res$p_value),
      padj = base::as.numeric(res$adj_p_value),
      ES = base::as.numeric(res$ES),
      NES = base::as.numeric(res$NES),
      size = base::as.integer(res$set_size),
      stringsAsFactors = FALSE
    )
  }
  out <- tryCatch(guarded(), error = function(e) {
    message("[hpgsea.run] WARNING: ", conditionMessage(e))
    NULL
  })
  if (base::is.null(out) || nrow(out) == 0) return(NULL)
  out <- out[base::order(out$pval, na.last = TRUE), , drop = FALSE]
  rownames(out) <- out$pathway
  out
}


#' Run fast one-sided positive GSEA with hpgsea
#'
#' @description Like \code{hpgsea.run()} but using the unsigned rank
#'   statistic \code{abs(fc)}, i.e. the analogue of
#'   \code{fgsea::fgseaSimple(..., scoreType = "pos")} as used for the
#'   up/down signature gene sets. Genes without a finite fold change are
#'   dropped from the ranking.
#'
#' @param gene_sets Named list of gene sets (a GMT). Should hold the
#'   up-regulation genes of each gene set followed by its down-regulation
#'   genes (as \code{rbind()} of the up and down matrices).
#' @param fc Named vector of (signed) gene-level statistics.
#'
#' @inheritParams hpgsea.run
#'
#' @return A data.frame with columns \code{pathway}, \code{pval},
#'   \code{padj}, \code{ES}, \code{NES} and \code{size}, or \code{NULL}.
#'
#' @noRd
hpgsea.runPos <- function(gene_sets, fc, nperm = 10000L, min_size = 2L,
                          max_size = Inf, seed = NULL,
                          alternative = "greater") {
  ## the unsigned rank statistic |fc|, as fgsea's scoreType "pos" uses.
  ## Genes without a finite fc cannot be ranked and are dropped here, not
  ## silently downstream.
  stat <- base::abs(base::as.vector(fc))
  names(stat) <- names(fc)
  keep <- base::is.finite(stat)
  if (any(!keep)) {
    message(
      "[hpgsea.runPos] dropping ", sum(!keep),
      " gene(s) with a missing fold change from the ranking"
    )
    stat <- stat[keep]
  }
  hpgsea.run(
    gene_sets = gene_sets,
    stats = stat,
    nperm = nperm,
    min_size = min_size,
    max_size = max_size,
    seed = seed,
    alternative = alternative
  )
}
