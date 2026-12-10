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
  if (!is.list(gene_sets) || length(gene_sets) == 0) {
    return(gset.hpgsea.empty())
  }
  gene_sets <- lapply(gene_sets, function(g) {
    g <- as.character(g)
    g <- g[!is.na(g) & nzchar(g)]
    g
  })
  ## hpgsea rejects empty sets; drop them (they are padded back by the
  ## callers with NA statistics, as fgsea did)
  gene_sets <- gene_sets[lengths(gene_sets) > 0]
  if (length(gene_sets) == 0) {
    return(gset.hpgsea.empty())
  }
  nms <- names(gene_sets)
  if (is.null(nms)) nms <- rep("", length(gene_sets))
  names(gene_sets) <- make.unique(as.character(nms), sep = "..")

  rval <- tryCatch(
    hpgsea::hpgsea(
      stats = stats,
      gene_sets = gene_sets,
      alpha = 1,
      nperm = as.integer(nperm),
      min_size = max(2L, as.integer(minSize)),
      max_size = max_size,
      sort = TRUE,
      seed = seed,
      alternative = alternative
    ),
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
    return(gset.hpgsea.empty())
  }
  as.data.frame(rval, stringsAsFactors = FALSE)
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
#'   callers already use for the \code{"fgsea"} method.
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
  ## can keep integer types (e.g. when every subset p-value is 0 or 1)
  res <- data.frame(
    pathway = as.character(out$set),
    pval = as.numeric(out$n_as_extreme) / as.numeric(out$n_same_sign),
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
#' @param pad Logical. If \code{TRUE} (default), return one row per input
#'   gene set (sets without genes in the ranking get \code{NA}). If
#'   \code{FALSE}, return only the tested sets, as the engine does.
#' @param add_leadingEdge Logical. If \code{TRUE}, add a
#'   \code{leadingEdge} column of empty lists, so a caller that used to keep
#'   fgsea's leading-edge genes can keep the column and leave it absent
#'   explicitly. Default \code{FALSE}.
#'
#' @return All columns of \code{gset.hpgsea.enrich()} plus \code{size}
#'   (the number of set genes present in the ranking), with one row per
#'   gene set of \code{gene_sets}, in its order and with its names as
#'   \code{rownames}. Sets that were outside \code{[minSize, maxSize]} or
#'   without genes in the ranking get \code{NA} statistics, as in fgsea.
#'
#' @details fgsea matches gene sets and statistics by position; this
#'   converts both to name matching, and restores the per-set row order
#'   the callers rely on.
#'
#' @noRd
gset.hpgsea.test <- function(stats, gene_sets, nperm = 1000, minSize = 2,
                             maxSize = Inf, seed = NULL,
                             alternative = "two.sided",
                             fgsea.scale = TRUE,
                             pad = TRUE,
                             add_leadingEdge = FALSE) {
  input <- gset.hpgsea.inputs(gene_sets, stats)
  input$names.used <- gset.hpgsea.names_used(input$gene_sets)
  res <- gset.hpgsea.enrich(input$stats, input$gene_sets,
    nperm = nperm, minSize = minSize, maxSize = maxSize, seed = seed,
    alternative = alternative
  )
  sizes <- gset.hpgsea.sizes(input$gene_sets, input$stats)
  names(sizes) <- as.character(names(input$gene_sets))
  ## sets the engine cannot test (fewer than 2 genes, or no genes left
  ## after the [minSize, maxSize] filter) keep NA
  if (length(sizes) > 0 && isTRUE(input$names.used)) sizes <- unname(sizes)
  if (!isTRUE(pad)) {
    if (is.null(res) || nrow(res) == 0) {
      out <- res
    } else if (isTRUE(input$names.used)) {
      out <- res
      out$size <- sizes[seq_len(nrow(res))]
    } else {
      out <- res[match(res$set, as.character(names(input$gene_sets))), , drop = FALSE]
      out$size <- sizes[as.character(out$set)]
    }
    if (isTRUE(fgsea.scale)) out$NES <- gset.hpgsea.nes_fgsea_scale(out)
    if (isTRUE(add_leadingEdge)) out$leadingEdge <- list(NULL)[rep(1L, nrow(out))]
    rownames(out) <- out$set
    return(out)
  }
  if (is.null(res) || nrow(res) == 0) {
    ## no set could be tested at minSize: return the sets that are within
    ## [minSize, maxSize] with NA statistics (fgsea's behaviour)
    keep <- sizes >= max(2, minSize) & sizes <= maxSize
    input$gene_sets <- input$gene_sets[keep]
    sizes <- sizes[keep]
    res <- NULL
  }
  out <- gset.hpgsea.align(res, input$gene_sets, names.used = input$names.used)
  ## also when no set could be tested: keep the engine's columns
  out <- out[, c(
    "set", "set_size", "ES", "NES", "n_same_sign", "n_as_extreme",
    "p_value", "adj_p_value"
  )]
  out$size <- sizes
  if (isTRUE(fgsea.scale)) out$NES <- gset.hpgsea.nes_fgsea_scale(out)
  if (isTRUE(add_leadingEdge)) out$leadingEdge <- list(NULL)[rep(1L, nrow(out))]
  rownames(out) <- out$set
  out
}

#' Reorder hpgsea results to a fixed gene-set list
#'
#' @param res A result frame returned by \code{gset.hpgsea.enrich()}.
#' @param gene_sets Named list of gene sets used to produce \code{res};
#'   its names and order define the row order of the output.
#' @param names.used Logical. \code{TRUE} when the engine had to rename the
#'   sets (empty or duplicated names) and \code{res} is therefore matched
#'   by position, not by name.
#'
#' @return A frame with the same columns as \code{res} and one row per gene
#'   set of \code{gene_sets}, in that order. Sets that were tested keep
#'   their statistics; sets outside \code{[minSize, maxSize]} or without
#'   genes in the ranking get \code{NA} statistics, as in fgsea.
#'
#' @noRd
gset.hpgsea.align <- function(res, gene_sets, names.used = FALSE) {
  sets <- names(gene_sets)
  if (is.null(sets)) sets <- rep("", length(gene_sets))
  sets <- as.character(sets)
  if (any(!nzchar(sets) | duplicated(sets))) {
    ## unnamed or duplicated sets cannot be matched back by name
    sets <- make.unique(sets, sep = "..")
  }
  out <- gset.hpgsea.empty()
  ## zero-row frames lose their columns when subset; keep them here
  out <- out[rep(NA_integer_, max(1L, length(sets))), , drop = FALSE]
  if (length(sets) == 0) {
    return(out[0, , drop = FALSE])
  }
  rownames(out) <- NULL
  out$set <- sets
  if (!is.null(res) && nrow(res) > 0) {
    ## with names.used, the engine ran on its own (uniquified) set names
    jj <- if (isTRUE(names.used)) {
      if (nrow(res) == length(sets)) seq_along(sets) else rep(NA_integer_, length(sets))
    } else {
      match(out$set, as.character(res$set))
    }
    kk <- which(!is.na(jj))
    for (col in intersect(colnames(out), colnames(res))) {
      out[[col]][kk] <- res[[col]][jj[kk]]
    }
  }
  out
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
#'   list of character vectors). Matrix gene-set membership is taken as
#'   the non-zero entries.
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
      gene_sets <- tapply(as.character(rownames(mat)[idx[, 1]]), idx[, 2], list)
      names(gene_sets) <- colnames(mat)[as.integer(names(gene_sets))]
    } else {
      gene_sets <- stats::setNames(
        lapply(seq_len(ncol(mat)), function(i) character(0)),
        colnames(mat)
      )
    }
  }
  if (!is.list(gene_sets)) {
    stop("gene_sets must be a list or a gene-set matrix")
  }
  if (is.null(names(gene_sets))) {
    gene_sets <- stats::setNames(gene_sets, rep("", length(gene_sets)))
  }
  nms <- as.character(names(gene_sets))
  keep <- !duplicated(nms)
  gene_sets <- gene_sets[keep]
  names(gene_sets) <- nms[keep]

  ## --- statistics
  if (is.matrix(stats) || is.data.frame(stats)) {
    if (ncol(stats) < 1) stop("stats must have at least one column")
    stats <- stats[, 1]
  }
  gn <- names(stats)
  stats <- as.numeric(stats)
  if (is.null(gn)) stop("stats must be a named numeric vector")
  keep <- !is.na(stats) & !is.na(gn) & nzchar(gn) & !duplicated(gn)
  stats <- stats::setNames(stats[keep], gn[keep])
  list(stats = stats, gene_sets = gene_sets)
}

#' Number of gene-set genes present in the ranking
#' @noRd
gset.hpgsea.sizes <- function(gene_sets, stats) {
  as.integer(vapply(gene_sets, function(g) {
    length(unique(as.character(g[!is.na(g) & nzchar(g) & g %in% names(stats)])))
  }, integer(1)))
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

#' Whether the engine has to rename the gene sets before testing
#'
#' @param gene_sets Named list of gene sets, as produced by
#'   \code{gset.hpgsea.inputs()}.
#'
#' @return \code{TRUE} when the names are empty or duplicated; the engine
#'   then runs on its own \code{make.unique()} names and the results must
#'   be aligned to the input sets by position instead of by name.
#' @noRd
gset.hpgsea.names_used <- function(gene_sets) {
  nms <- names(gene_sets)
  is.null(nms) || anyDuplicated(nms) > 0L || any(!nzchar(nms))
}
