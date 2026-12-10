##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##
## Thin wrapper around the hpGSEA engine that returns playbase's fgsea-style
## result tables. hpgsea is the engine behind every pre-ranked GSEA test in
## playbase (the "fgsea" gene-set method, MOFA factor enrichment, word cloud,
## signature connectivity, stats.numsig and the AI report drug MOA/target
## enrichment).
##

#' Run pre-ranked GSEA with the hpGSEA engine
#'
#' @description Internal engine behind every pre-ranked GSEA test in
#'   playbase. It calls \code{\link[hpgsea]{hpgsea}} and reshapes its output to
#'   the fgsea-style result table callers of the \code{"fgsea"} gene-set
#'   method expect.
#'
#' @param gene_sets Named list of gene sets (character vectors).
#' @param stats Named numeric vector of gene-level statistics. Genes that are
#'   not ranked (NA) are ignored; names must be unique.
#' @param nperm Number of permutations, passed to \code{hpgsea}.
#' @param min_size Minimum gene set size after intersecting with \code{stats}.
#'   hpgsea requires at least 2; smaller sets are reported as untested.
#' @param max_size Maximum gene set size (hpgsea default: unlimited).
#' @param scoreType One of \code{"std"} (weighted, two-sided; the fgsea
#'   default), \code{"pos"} (weighted, one-sided, positive enrichment only;
#'   ES and NES are reported positive) or \code{"neg"} (one-sided, negative
#'   enrichment only; ES and NES are reported negative).
#' @param seed Optional integer seed. Results (NES and p-values) are
#'   otherwise random between runs, as with fgsea.
#' @param sort Sort rows by ascending p-value. \code{FALSE} keeps the gene
#'   set order of \code{gene_sets}.
#' @param leading_edge Include the leading-edge genes of every set.
#'   \code{TRUE} computes them with the classic GSEA rule, as fgsea does;
#'   \code{"unweighted"} returns all members of the set instead (cheap, used
#'   where only the overlap with a query is needed); \code{FALSE} returns no
#'   \code{leadingEdge} column at all.
#'
#' @return A \code{data.frame} with one row per gene set (in the order of
#'   \code{gene_sets}) and the fgsea-style columns \code{pathway},
#'   \code{pval}, \code{padj}, \code{ES}, \code{NES}, \code{size} and, unless
#'   \code{leading_edge = FALSE}, a list column \code{leadingEdge}. Gene sets
#'   with fewer than \code{min_size} ranked members (hpgsea cannot test them)
#'   are returned with \code{ES}, \code{NES}, \code{pval} and \code{padj}
#'   set to \code{NA} (their \code{size}, the number of ranked members, is
#'   still reported) and an empty leading edge. If no gene set can be tested,
#'   a zero-row table is returned.
#'
#' @details hpgsea does not return leading-edge genes. When requested they
#'   are recomputed by \code{.hpgsea_leading_edge()} with the classic GSEA
#'   rule over the genes ordered by descending \code{stats}.
#'
#'   The engine calls \code{hpgsea()} unqualified; it is bound into the
#'   package namespace at load time (see \code{.onLoad} in \code{R/zzz.R}).
#'
#'   The ES and NES are hpgsea scores: the area under the running sum and its
#'   permutation normalization. The sign still tells up (positive) from down
#'   (negative) enrichment, and the p/q-values keep their meaning, but the
#'   ES/NES are not on the fgsea scale and are not comparable with older
#'   results.
#'
#' @importFrom hpgsea hpgsea
#' @noRd
.hpgsea_engine <- function(gene_sets, stats,
                           nperm = 10000,
                           min_size = 2L,
                           max_size = Inf,
                           scoreType = c("std", "pos", "neg"),
                           seed = NULL,
                           sort = TRUE,
                           leading_edge = FALSE) {
  scoreType <- match.arg(scoreType)
  empty_out <- function() {
    out <- data.frame(
      pathway = character(0), pval = numeric(0), padj = numeric(0),
      ES = numeric(0), NES = numeric(0), size = integer(0),
      stringsAsFactors = FALSE
    )
    if (leading_edge != FALSE) out$leadingEdge <- list()
    out
  }

  ## a genes x gene-sets matrix is the usual mix-up: fail loudly instead of
  ## returning nothing
  if (!is.list(gene_sets)) {
    stop(".hpgsea_engine: gene_sets must be a named list of gene vectors")
  }
  if (length(gene_sets) == 0) return(empty_out())
  if (is.null(names(gene_sets))) {
    stop(".hpgsea_engine: gene_sets must be a named list")
  }
  if (is.null(names(stats))) stop(".hpgsea_engine: stats must have names")

  ## hpgsea rejects NA and duplicated names
  ok <- !is.na(stats) & !is.na(names(stats)) & nzchar(names(stats))
  stats <- stats[ok]
  stats <- stats[!duplicated(names(stats))]
  if (length(stats) < 3) return(empty_out())

  ## hpgsea requires at least 2 ranked members. Count the ranked members of
  ## every set first (reported as `size`); sets with fewer than 2 are left
  ## out of the test and reported as untested.
  size0 <- vapply(gene_sets, function(s) {
    length(unique(as.character(s[s %in% names(stats)])))
  }, integer(1), USE.NAMES = FALSE)
  gene_sets <- lapply(gene_sets, function(s) {
    s <- unique(as.character(s[s %in% names(stats)]))
    if (length(s) < 2) character(0) else s
  })
  tested <- names(gene_sets)[lengths(gene_sets, use.names = FALSE) > 0]
  if (length(tested) > 0) {
    tested <- tested[lengths(gene_sets[tested], use.names = FALSE) <= max_size]
  }

  ## hpgsea treats gene names with a ";u"/";d" suffix as a directional gene
  ## set. playbase gene sets are not directional: make sure a gene name can
  ## never trigger that interpretation.
  if (length(tested) > 0) {
    terms <- unlist(gene_sets[tested], use.names = FALSE)
    if (any(grepl(";[ud]{1}$", terms))) {
      ## the sets with fewer than 2 members are already empty here; keep
      ## their counts and scrub only what is left of the others
      keep <- lengths(gene_sets, use.names = FALSE) > 0
      stats <- stats[!grepl(";[ud]{1}$", names(stats))]
      if (length(stats) < 3) return(empty_out())
      gene_sets[keep] <- lapply(gene_sets[keep], function(s) s[!grepl(";[ud]{1}$", s)])
      ## the scrub may leave a tested set with fewer than 2 ranked members:
      ## apply the same rule as above and report the remaining members
      size0[keep] <- vapply(gene_sets[keep], length, integer(1), USE.NAMES = FALSE)
      gene_sets[keep] <- lapply(gene_sets[keep], function(s) {
        if (length(s) < 2) character(0) else s
      })
      tested <- names(gene_sets)[lengths(gene_sets, use.names = FALSE) > 0]
      if (length(tested) > 0) {
        tested <- tested[lengths(gene_sets[tested], use.names = FALSE) <= max_size]
      }
    }
  }

  res <- NULL
  if (length(tested) > 0) {
    alternative <- c(std = "two.sided", pos = "greater", neg = "less")[[scoreType]]
    res <- try(
      ## unqualified call: this is the form the DESCRIPTION dependency
      ## scanner (dev/functions.R -> renv) detects. The package namespace
      ## import is added explicitly at load time (see .onLoad in R/zzz.R)
      hpgsea(
        stats = stats,
        gene_sets = gene_sets[tested],
        nperm = as.integer(nperm),
        min_size = max(2L, as.integer(min_size)),
        max_size = max_size,
        sort = FALSE,
        seed = if (is.null(seed)) NULL else as.integer(seed),
        alternative = alternative
      ),
      silent = TRUE
    )
    if (inherits(res, "try-error")) {
      warning(
        ".hpgsea_engine: hpgsea failed (",
        conditionMessage(attr(res, "condition")), ")"
      )
      res <- NULL
    }
  }

  out <- data.frame(
    pathway = names(gene_sets),
    pval = NA_real_, padj = NA_real_, ES = NA_real_, NES = NA_real_,
    size = size0,
    stringsAsFactors = FALSE, check.names = FALSE
  )
  if (!is.null(res) && nrow(res) > 0) {
    ## untested/undefined sets keep NA values
    ii <- match(res$set, out$pathway)
    out$ES[ii] <- res$ES
    out$NES[ii] <- res$NES
    out$pval[ii] <- res$p_value
    out$padj[ii] <- res$adj_p_value
    out$size[ii] <- res$set_size
  }
  ## hpgsea tests the one-sided alternatives itself (greater for "pos", less
  ## for "neg") but still reports the ES of the data. Keep the fgsea
  ## convention that every score has the sign of the test: positive ES and
  ## NES for "pos", negative ES and NES for "neg".
  if (scoreType == "pos") {
    out$ES <- abs(out$ES)
    out$NES <- abs(out$NES)
  }
  if (scoreType == "neg") {
    out$ES <- -abs(out$ES)
    out$NES <- -abs(out$NES)
  }

  if (leading_edge != FALSE && nrow(out) > 0) {
    le <- if (identical(leading_edge, "unweighted")) {
      ## all members of the set, in ranked order
      rk <- order(stats, decreasing = TRUE)
      pos <- seq_along(stats)[rk]
      names(pos) <- names(stats)[rk]
      lapply(gene_sets, function(s) as.character(s[order(pos[s])]))
    } else {
      .hpgsea_leading_edge(gene_sets, stats, out$NES)
    }
    out$leadingEdge <- unname(le)
  }
  if (isTRUE(sort) && nrow(out) > 0) {
    out <- out[order(out$pval, na.last = TRUE), , drop = FALSE]
    rownames(out) <- NULL
  }
  out
}

#' Leading edge of pre-ranked gene sets
#'
#' @description Recomputes the GSEA leading-edge genes for the
#'   \code{.hpgsea_engine} results: with the classic definition, the set
#'   genes at or above (positive enrichment) or at or below (negative
#'   enrichment) the most extreme point of the running sum over the genes
#'   ordered by descending \code{stats}. This is the rule fgsea applies to
#'   its (non-normalized) ES.
#'
#' @param gene_sets Named list of gene sets whose members are in
#'   \code{names(stats)}.
#' @param stats Named numeric vector of gene-level statistics.
#' @param NES Normalized enrichment score of each set (same order as
#'   \code{gene_sets}); its sign selects the direction, \code{NA} (untested
#'   set) gives an empty leading edge.
#'
#' @return List of character vectors, one per gene set, in the order of the
#'   descending ranked list.
#'
#' @details The running sum is classic GSEA (weighted by \code{abs(stats)}),
#'   evaluated at the set genes only. For the \code{i}-th set gene at rank
#'   \code{pos}: \code{cumsum(abs(stats)[pos])[i]} is
#'   \code{sum(hit weights up to pos)}, and \code{pos - seq_len(m)} its
#'   misses, so the value is
#'   \code{sum(hit weights up to i)/sum(w) - misses(i)/(n - m)}, which is the
#'   same quantity as fgsea's cumulative hit/miss sum (its cumulated hits
#'   skip the miss positions) and equals zero before the first hit and at the
#'   last position of the list. Taking the sign of the running sum by the
#'   test direction (as fgsea does, \code{R/TieOrder "last"}) means
#'   \code{which.max()} is a last-tied maximum for positive enrichment and
#'   \code{which.min()} a first-tied minimum for negative enrichment.
#'
#' @noRd
.hpgsea_leading_edge <- function(gene_sets, stats, NES) {
  ## every set gets the same shape, tested or not (one character list
  ## element per gene set, NULL only for a set without members)
  out <- lapply(gene_sets, function(s) character(0))
  names(out) <- names(gene_sets)
  stats <- sort(stats, decreasing = TRUE)
  genes <- names(stats)
  n <- length(stats)
  W <- abs(unname(stats))
  set_pos <- lapply(gene_sets, function(s) sort(match(s, genes)))

  for (k in seq_along(gene_sets)) {
    pos <- set_pos[[k]]
    pos <- pos[!is.na(pos)]
    if (length(pos) == 0 || is.na(NES[k])) next
    m <- length(pos)
    ## Classic running sum, evaluated once per set gene (positions sorted
    ## ascending, so pos == seq_len(m) before it are the hits so far):
    ##   hit term    = sum of the weights of the hits up to pos
    ##   miss term   = pos - (number of hits so far)
    ##   run(pos)    = hit/sum(w) - miss/(n - m), zero at both list ends
    ## then oriented by the test direction.
    run <- cumsum(W[pos]) / sum(W[pos])
    ## a set that covers every ranked gene has no miss term
    if (n > m) run <- run - (pos - seq_len(m)) / (n - m)
    run <- run * sign(NES[k])
    ## positive enrichment: the LAST of the tied maxima, as fgsea's
    ## which.max() on the sign-oriented classic sum; negative enrichment
    ## (run negated): the FIRST of the tied minima
    extreme <- if (NES[k] > 0) max(which(run == max(run))) else which.max(run)
    out[[k]] <- if (NES[k] > 0) genes[pos[pos <= pos[extreme]]] else genes[pos[pos >= pos[extreme]]]
  }
  out
}
