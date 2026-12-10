##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

## ========================================================================
## ============== fast pre-ranked GSEA (hpgsea engine) ====================
## ========================================================================
## playbase's "fgsea" gene-set method keeps its name, output slot and
## fgsea-style result columns, but runs on the hpgsea engine. These helpers
## are the single adapter between the two so every caller gets the same
## contract.
## ========================================================================

#' Run the fast pre-ranked GSEA engine
#'
#' @description Runs a pre-ranked gene-set enrichment test on the fast
#'   engine and keeps hpgsea's own result frame.
#'
#' @param stats Named numeric vector of gene-level statistics.
#' @param gene_sets Named list of character vectors with gene names. The
#'   gene names must match the names of \code{stats}.
#' @param nperm Number of permutations.
#' @param minSize Minimum gene-set size (genes present in \code{stats}).
#'   Default 2, the minimum hpgsea supports.
#' @param maxSize Maximum gene-set size. Default is all genes of \code{stats}.
#' @param alternative One of \code{"two.sided"}, \code{"less"} or
#'   \code{"greater"}, as in \code{hpgsea::hpgsea()}.
#' @param seed Optional integer seed for the permutations.
#'
#' @return A \code{data.frame} with the hpgsea columns \code{set},
#'   \code{set_size}, \code{ES}, \code{NES}, \code{n_same_sign},
#'   \code{n_as_extreme}, \code{p_value} and \code{adj_p_value}.
#'
#' @details Genes are matched by name, not by position, so the index-based
#'   input of \code{fgsea::fgsea()} must be converted first (see
#'   \code{gset.hpgsea.inputs()}). hpgsea requires at least three genes and
#'   throws an error when every set is below \code{minSize} or no set gene is
#'   present in \code{stats}; fgsea returned \code{NA} rows for such calls,
#'   so those cases return an empty (zero-row) frame here and the callers
#'   pad it to their sets.
#'
#' @noRd
gset.hpgsea.enrich <- function(stats,
                               gene_sets,
                               nperm = 1000,
                               minSize = 2,
                               maxSize = Inf,
                               alternative = "two.sided",
                               seed = NULL) {
  max_size <- if (is.infinite(maxSize)) .Machine$integer.max else as.integer(maxSize)
  if ((!is.list(gene_sets) && !is.matrix(gene_sets) && !is.data.frame(gene_sets)) ||
      length(gene_sets) == 0) {
    return(gset.hpgsea.empty())
  }
  inp <- gset.hpgsea.inputs(gene_sets, stats)
  stats <- inp$stats
  gene_sets <- inp$gene_sets
  ## hpgsea rejects empty sets: they are not tested and keep their NA row
  empty <- lengths(gene_sets) == 0
  if (all(empty)) {
    return(gset.hpgsea.empty())
  }

  ## unmatched input sets (by name, like the caller) are padded with NA
  provided <- names(gene_sets)
  if (is.null(provided)) provided <- rep("", length(gene_sets))
  provided <- as.character(provided)
  nms <- gset.hpgsea_names(provided)
  names(gene_sets) <- nms

  ## the engine call: `seed` only exists in some hpgsea builds (the CI image
  ## has one without it), so it is passed only when the installed engine
  ## accepts it; an integer seed still makes a run reproducible where it does
  args <- list(
    stats = stats,
    gene_sets = gene_sets[!empty],
    alpha = 1,
    nperm = as.integer(nperm),
    min_size = max(2L, as.integer(minSize)),
    max_size = max_size,
    sort = TRUE,
    alternative = alternative
  )
  if (!is.null(seed) && "seed" %in% names(formals(hpgsea::hpgsea))) {
    args$seed <- seed
  }
  ## only the sets inside [minSize, maxSize] are testable: hpgsea aborts the
  ## whole call on an out-of-range set, and one broad GO term in a real gmt
  ## would otherwise cost every other set its result
  size <- gset.hpgsea.sizes(gene_sets, stats)
  testable <- size >= max(2L, as.integer(minSize)) & size <= max_size
  if (!any(testable)) {
    return(NULL)
  }
  args$gene_sets <- gene_sets[testable]
  rval <- tryCatch(
    do.call(hpgsea::hpgsea, args),
    error = function(e) {
      msg <- conditionMessage(e)
      known <- c(
        "at least 3 nonmissing", "fewer than `min_size`", "more than `max_size`",
        "No elements of `gene_sets`", "No gene sets with at least"
      )
      if (any(vapply(known, grepl, logical(1), x = msg, fixed = TRUE))) {
        return(NULL)
      }
      stop(e)
    }
  )
  if (is.null(rval) || !is.data.frame(rval) || nrow(rval) == 0) {
    rval <- gset.hpgsea.empty()
  }
  rval <- as.data.frame(rval, stringsAsFactors = FALSE)
  ## the engine only returns the sets it tested: give the other input sets
  ## their own NA row (as fgsea's per-set output did), matched by name
  jj <- match(nms, as.character(rval$set))
  out <- gset.hpgsea.empty()
  out <- out[rep(NA_integer_, max(1L, length(nms))), , drop = FALSE]
  rownames(out) <- NULL
  out$set <- nms
  kk <- which(!is.na(jj))
  for (col in setdiff(colnames(out), "set")) {
    out[[col]][kk] <- rval[[col]][jj[kk]]
  }
  out <- out[, colnames(gset.hpgsea.empty()), drop = FALSE]
  out
}

#' Empty result frame matching the shape of gset.hpgsea.enrich()
#' @noRd
gset.hpgsea.empty <- function() {
  data.frame(
    set = character(0), set_size = integer(0), ES = numeric(0),
    NES = numeric(0), n_same_sign = integer(0), n_as_extreme = integer(0),
    p_value = numeric(0), adj_p_value = numeric(0),
    stringsAsFactors = FALSE
  )
}

#' Rename hpgsea columns to the fgsea names
#'
#' @param res A result frame returned by \code{gset.hpgsea.enrich()}.
#'
#' @return The same frame, sorted by p-value, with \code{set},
#'   \code{set_size}, \code{p_value} and \code{adj_p_value} renamed to
#'   \code{pathway}, \code{size}, \code{pval} and \code{padj}, the names
#'   callers already use for the \code{"fgsea"} method. \code{pval} is the
#'   engine's own \code{p_value} (never recomputed here).
#'
#' @details The leading-edge gene lists of fgsea are not produced by the
#'   hpgsea engine without extra computation over the permutations, so this
#'   adapter does not fabricate a \code{leadingEdge} column. Callers that
#'   exposed leading-edge genes handle its absence explicitly, the same way
#'   fgsea itself omits it for the score types that cannot produce it.
#'
#' @noRd
gset.hpgsea.as_fgsea <- function(res) {
  if (is.null(res) || nrow(res) == 0) {
    out <- gset.hpgsea.empty()
  } else {
    out <- res
  }
  out <- as.data.frame(out)
  ## a fresh frame with the fgsea types: assigning into the engine frame
  ## can keep integer types (the frame is built row by row as values come
  ## in, e.g. when every subset p-value turns out to be 0 or 1)
  res <- data.frame(
    pathway = as.character(out$set),
    pval = as.numeric(out$p_value),
    padj = as.numeric(out$adj_p_value),
    ES = as.numeric(out$ES),
    NES = as.numeric(out$NES),
    size = as.integer(out$set_size),
    stringsAsFactors = FALSE
  )
  rownames(res) <- as.character(out$set)
  res[order(res$pval, res$pathway), , drop = FALSE]
}

#' Test gene sets and return one row per input gene set
#'
#' @param stats Named numeric vector of gene-level statistics. Genes
#'   without a value are dropped.
#' @param gene_sets Named list of character vectors with gene names (a gmt
#'   list) or a gene-set matrix with genes in rows and gene sets in columns.
#' @param nperm,minSize,maxSize,seed,alternative Passed to
#'   \code{gset.hpgsea.enrich()}.
#' @param fgsea.scale Logical. If \code{TRUE} (default), rescale \code{NES}
#'   to fgsea's normalisation with \code{gset.hpgsea.nes_fgsea_scale()}, so
#'   a caller that ranks or scores on NES keeps the scale it had with fgsea.
#'   The rescale is approximate: see \code{gset.hpgsea.nes_fgsea_scale()}.
#' @param pad Logical. \code{TRUE} (default) keeps one row per input gene
#'   set, with \code{NA} statistics for the sets the engine could not test,
#'   as fgsea did. \code{FALSE} returns only the tested sets.
#' @param add_leadingEdge Logical. If \code{TRUE}, add a
#'   \code{leadingEdge} column, so a caller that used to read fgsea's
#'   leading-edge genes gets a column instead of an error. The hpgsea
#'   engine does not compute them, so it holds \code{NA}.
#'
#' @return All columns of \code{gset.hpgsea.enrich()} plus \code{size}
#'   (the number of set genes present in the ranking), one row per input gene
#'   set in input order, with the set names as \code{row.names} (made
#'   unique) and in the \code{set} column. Sets outside
#'   \code{[minSize, maxSize]}, with a single gene or without genes in the
#'   ranking have \code{NA} statistics: no result is made up for them.
#'
#' @details fgsea matches gene sets and statistics by position; this
#'   converts both to name matching. Unnamed and duplicated gene-set names
#'   are made unique (as the engine does for its own run) and results are
#'   mapped back to the caller's sets by name, never by position, so a set
#'   the engine drops never shifts the statistics onto another set.
#'
#' @noRd
gset.hpgsea.test <- function(stats, gene_sets, nperm = 1000, minSize = 2,
                             maxSize = Inf, seed = NULL,
                             alternative = "two.sided",
                             fgsea.scale = TRUE,
                             pad = TRUE,
                             add_leadingEdge = FALSE) {
  input <- gset.hpgsea.inputs(gene_sets, stats)
  sets0 <- as.character(names(input$gene_sets))
  ## enrich() already keeps one row per input set, in input order (no
  ## second engine call here: the compile of this function must stay simple)
  out <- gset.hpgsea.enrich(input$stats, input$gene_sets,
    nperm = nperm, minSize = minSize, maxSize = maxSize, seed = seed,
    alternative = alternative
  )
  ## an empty engine result (all sets empty, a swallowed engine error or no
  ## rows back): return the empty frame instead of growing a 0-row frame
  if (is.null(out) || nrow(out) == 0L) {
    ## all sets empty, a swallowed engine error, or no set testable
    return(gset.hpgsea.empty())
  }
  out$size <- gset.hpgsea.sizes(input$gene_sets, input$stats)
  ## the rows are still in input order here: name them, then subset by a
  ## logical vector (an empty selection must keep the columns)
  out$set <- sets0
  if (!isTRUE(pad)) {
    out <- out[!is.na(out$p_value), , drop = FALSE]
  }
  if (isTRUE(fgsea.scale)) out$NES <- gset.hpgsea.nes_fgsea_scale(out)
  if (isTRUE(add_leadingEdge)) out$leadingEdge <- list(NULL)[rep(1L, nrow(out))]
  ## row names: the set names, made unique (duplicates are allowed)
  rownames(out) <- make.unique(as.character(out$set))
  out
}

#' Number of gene-set genes present in the ranking
#' @noRd
gset.hpgsea.sizes <- function(gene_sets, stats) {
  ## build the gene -> rank membership once, then only index it per set
  genes <- unique(unlist(gene_sets, use.names = FALSE))
  genes <- as.character(genes[!is.na(genes) & nzchar(genes)])
  in.rank <- genes %in% names(stats)
  as.integer(vapply(gene_sets, function(g) {
    g <- unique(as.character(g[!is.na(g) & nzchar(g)]))
    sum(in.rank[match(g, genes)], na.rm = TRUE)
  }, integer(1)))
}

#' Unique set names used for the engine run
#'
#' @param nms Character vector of gene-set names, possibly empty or
#'   duplicated.
#'
#' @return \code{make.unique(nms)} (\code{".."} separator), the names
#'   \code{gset.hpgsea.enrich()} gives the sets before calling the engine.
#'   Both sides derive the names the same way, so results can be mapped
#'   back to the caller's names by name, never by position.
#'
#' @noRd
gset.hpgsea_names <- function(nms) {
  make.unique(as.character(nms), sep = "..")
}

#' Rescale the engine's NES to the fgsea normalisation
#'
#' @param res A result frame returned by \code{gset.hpgsea.enrich()}, with
#'   \code{ES}, \code{NES}, \code{n_same_sign} and \code{n_as_extreme}.
#'
#' @return \code{res$NES} rescaled to the fgsea scale. hpgsea's NES divides
#'   ES by \code{sum_ES_perm / n_same_sign}, the mean of the ES of the
#'   permutations with the same sign. fgsea's \code{fgseaSimple()} divides
#'   ES by the mean of the absolute value of those permutations, which for
#'   \code{n_as_extreme} permutations at least as extreme as the observed ES
#'   is \code{abs(mean(ES_perm)) * (1 + 2 * n_as_extreme / n_same_sign)}.
#'   The sign and the ordering of the sets are unchanged.
#'
#' @details The correction is the closed form of \code{mean(abs(ES_perm))},
#'   the only permutation statistic hpgsea does not report. It assumes that
#'   the permutations counted in \code{n_as_extreme} are the same-sign
#'   permutations with the largest absolute ES, as farthest-point
#'   resampling defines them.
#'
#' @noRd
gset.hpgsea.nes_fgsea_scale <- function(res) {
  if (is.null(res) || nrow(res) == 0) {
    return(numeric(0))
  }
  nes <- res$NES
  n <- res$n_same_sign
  k <- res$n_as_extreme
  if (is.null(n) || is.null(k) || length(nes) == 0) {
    return(nes)
  }
  ok <- !is.na(nes) & !is.na(n) & !is.na(k) & n > 0
  nes[ok] <- nes[ok] / (1 + 2 * k[ok] / n[ok])
  nes
}


#' Convert fgsea-style inputs to the hpgsea input format
#'
#' @param gene_sets Gene sets as a named list of character vectors (a gmt
#'   list) or as a gene-set matrix, binary or not, with genes in rows and
#'   gene sets in columns.
#' @param stats Gene-level statistic. A named numeric vector, or a
#'   one-column matrix/data.frame (e.g. the output of
#'   \code{limma::topTable()}) whose first column is taken.
#'
#' @return A list with \code{stats} (a named numeric vector without
#'   missing values and with unique names) and \code{gene_sets} (a named
#'   list of character vectors, keeping every input set: unnamed or
#'   duplicated names are resolved later, in \code{gset.hpgsea.test()}).
#'   Matrix gene-set membership is taken as the non-zero entries.
#'
#' @details fgsea accepts matrices for both arguments and matches them by
#'   position, whereas hpgsea matches gene sets to statistics by name. This
#'   function performs that conversion so the callers do not have to.
#'
#' @noRd
gset.hpgsea.inputs <- function(gene_sets, stats) {
  ## --- gene sets
  if (is.matrix(gene_sets) || is.data.frame(gene_sets)) {
    mat <- as.matrix(gene_sets)
    if (is.null(colnames(mat))) {
      stop("gene-set matrix must have named columns (gene set names)")
    }
    if (is.null(rownames(mat))) {
      ## a positional match cannot be preserved without gene names
      stop("gene-set matrix must have named rows (gene names)")
    }
    idx <- Matrix::which(mat != 0, arr.ind = TRUE)
    if (nrow(idx) > 0) {
      ## factor() so all-zero columns are kept as empty sets, in order:
      ## tapply() fills groups without observations with `default`
      gene_sets <- tapply(
        as.character(rownames(mat)[idx[, 1]]), factor(idx[, 2], seq_len(ncol(mat))),
        list,
        default = character(0)
      )
    } else {
      gene_sets <- stats::setNames(
        lapply(seq_len(ncol(mat)), function(i) character(0)),
        colnames(mat)
      )
    }
    ## names through the group indices, as mat2gmt() does
    names(gene_sets) <- colnames(mat)[as.integer(names(gene_sets))]
  }
  if (!is.list(gene_sets)) {
    stop("gene_sets must be a list or a gene-set matrix")
  }
  if (is.null(names(gene_sets))) {
    gene_sets <- stats::setNames(gene_sets, rep("", length(gene_sets)))
  }
  names(gene_sets) <- as.character(names(gene_sets))

  ## --- statistics
  if (is.matrix(stats) || is.data.frame(stats)) {
    if (ncol(stats) < 1) stop("stats must have at least one column")
    ## e.g. limma::topTable(): the genes are the row names, not the column name
    rn <- rownames(stats)
    stats <- stats[, 1]
    if (!is.null(rn)) stats <- stats::setNames(as.numeric(stats), rn)
  }
  gn <- names(stats)
  stats <- as.numeric(stats)
  if (is.null(gn)) stop("stats must be a named numeric vector")
  keep <- !is.na(stats) & !is.na(gn) & nzchar(gn) & !duplicated(gn)
  stats <- stats::setNames(stats[keep], gn[keep])
  list(stats = stats, gene_sets = gene_sets)
}
