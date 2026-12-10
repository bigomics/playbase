##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

## The hpGSEA engine wrapper keeps the fgsea-style result tables that callers
## of the "fgsea" gene-set method depend on.

## Independent, single-set implementation of the classic GSEA running sum,
## used as the reference for the leading-edge genes. The direction takes the
## sign of the most extreme value (positive on ties); for a positive result
## the extreme is the LAST tied maximum, for a negative one the FIRST tied
## minimum.
gsea_reference <- function(set, stats, direction = NA) {
  stats <- sort(stats, decreasing = TRUE, method = "radix")
  genes <- names(stats)
  n <- length(stats)
  inset <- genes %in% set
  m <- sum(inset)
  hit <- ifelse(inset, abs(stats) / sum(abs(stats[inset])), 0)
  running <- cumsum(hit) - cumsum(!inset) / (n - m)
  ## direction: the ES sign when given (it is what the engine uses), else
  ## the sign of the most extreme value, positive on ties
  if (is.na(direction)) direction <- if (max(abs(running)) == max(running)) 1 else -1
  if (direction > 0) {
    ## leading edge: the set genes at or above the LAST maximum, which is
    ## where fgsea (which.max after orienting the sum) puts it
    peak <- n - match(max(running), rev(running)) + 1
    genes[inset & seq_len(n) <= peak]
  } else {
    ## negative enrichment: the set genes at or below the minimum
    bottom <- match(min(running), running)
    genes[inset & seq_len(n) >= bottom]
  }
}

## Unqualified access to the internal engine wrapper, from the installed
## package when the tests run against it, otherwise from R/ of the working
## tree.
.hpgsea_engine <- function(...) {
  if (exists(".hpgsea_engine", envir = asNamespace("playbase"), inherits = FALSE)) {
    get(".hpgsea_engine", envir = asNamespace("playbase"))(...)
  } else {
    e <- new.env()
    f <- file.path(testthat::test_path("..", ".."), "R", "gset-hpgsea.R")
    if (!file.exists(f)) skip("the hpGSEA engine is not available")
    sys.source(f, envir = e)
    get(".hpgsea_engine", envir = e)(...)
  }
}

hpgsea_test_ranking <- function() {
  set.seed(2024)
  genes <- paste0("G", 1:500)
  stats <- stats::setNames(stats::rnorm(500), genes)
  list(stats = stats, genes = genes)
}

test_that(".hpgsea_engine returns the fgsea-style columns in gene set order", {
  skip_if_not_installed("hpgsea")
  x <- hpgsea_test_ranking()
  top <- x$genes[order(-x$stats)][1:60]
  bottom <- x$genes[order(x$stats)][1:40]
  gmt <- list(
    UP = top,
    DN = bottom,
    MIXED = sample(x$genes, 80)
  )

  res <- .hpgsea_engine(gmt, x$stats, nperm = 1000, seed = 1)
  expect_s3_class(res, "data.frame")
  expect_named(res, c("pathway", "pval", "padj", "ES", "NES", "size"))
  expect_identical(res$pathway, names(gmt))
  expect_true(all(res$size == lengths(gmt)))
  expect_true(all(!is.na(res$pval)))

  ## sign convention: up-set positive, down-set negative
  expect_gt(res$NES[res$pathway == "UP"], 0)
  expect_lt(res$NES[res$pathway == "DN"], 0)
  expect_equal(res$pval[res$pathway == "UP"], min(res$pval))

  ## the same seed gives the same result
  res2 <- .hpgsea_engine(gmt, x$stats, nperm = 1000, seed = 1)
  expect_equal(res, res2)
})

test_that(".hpgsea_engine reproduces classic GSEA leading-edge genes", {
  skip_if_not_installed("hpgsea")
  x <- hpgsea_test_ranking()
  sorted <- x$genes[order(-x$stats)]
  gmt <- list(
    UP = c(sorted[1:50], sorted[300:330]),
    DN = x$genes[order(x$stats)][1:40],
    MIXED = sample(x$genes, 80)
  )

  ## the direction of the leading edge is taken from the ES sign, which is
  ## as variable near zero as in fgsea; compare each set in the direction
  ## that agrees with the engine (its ES/NES set it)
  ## a strongly enriched set first: its direction and leading edge are
  ## unambiguous
  gmt1 <- list(UP = gmt$UP, DN = gmt$DN)
  res1 <- .hpgsea_engine(gmt1, x$stats, nperm = 2000, seed = 1, leading_edge = TRUE)
  expect_setequal(
    res1$leadingEdge[[match("UP", res1$pathway)]],
    gsea_reference(gmt$UP, x$stats, direction = 1)
  )
  expect_setequal(
    res1$leadingEdge[[match("DN", res1$pathway)]],
    gsea_reference(gmt$DN, x$stats, direction = -1)
  )
  expect_gt(res1$NES[res1$pathway == "UP"], 0)
  expect_lt(res1$NES[res1$pathway == "DN"], 0)

  res <- .hpgsea_engine(gmt, x$stats, nperm = 5000, seed = 2,
    leading_edge = TRUE)
  direction <- function(k) sign(res$NES[res$pathway == k])
  expect_type(res$leadingEdge, "list")
  ## the leading edge of every set is the one of its direction
  for (k in c("UP", "DN")) {
    le <- res$leadingEdge[[match(k, res$pathway)]]
    msg <- paste("set", k, "NES", round(res$NES[res$pathway == k], 4))
    expect_true(setequal(le, gsea_reference(gmt[[k]], x$stats,
      direction = direction(k)
    )), info = msg)
  }

  ## untested set -> empty leading edge
  small <- c(UP = list(sorted[1:50]), ONE = list(sorted[1]))
  res2 <- .hpgsea_engine(small, x$stats, nperm = 100, seed = 2,
    leading_edge = TRUE)
  expect_true(all(is.na(res2[res2$pathway == "ONE", c("pval", "padj", "ES", "NES")])))
  expect_length(res2$leadingEdge[[match("ONE", res2$pathway)]], 0)
})

test_that(".hpgsea_engine handles scoreType, sorting and size limits", {
  skip_if_not_installed("hpgsea")
  x <- hpgsea_test_ranking()
  gmt <- list("SET%a" = x$genes[order(-x$stats)][1:50],
    "SET b" = sample(x$genes, 40))

  ## one-sided positive test: all NES positive
  pos <- .hpgsea_engine(gmt, abs(x$stats), nperm = 500, seed = 3,
    scoreType = "pos")
  expect_true(all(pos$NES > 0))
  expect_true(all(pos$ES > 0))

  ## sort=FALSE keeps the input order
  uns <- .hpgsea_engine(gmt, x$stats, nperm = 200, seed = 3,
    sort = FALSE)
  expect_identical(uns$pathway, names(gmt))

  ## size limits: sets that cannot be tested are reported, not dropped
  disc <- .hpgsea_engine(gmt, x$stats, nperm = 100, seed = 3,
    max_size = 45, sort = FALSE)
  expect_identical(disc$pathway, names(gmt))
  expect_true(all(is.na(disc[disc$pathway == "SET%a", c("pval", "NES")])))
  expect_false(is.na(disc$pval[disc$pathway == "SET b"]))

  ## nothing testable -> zero-row table with the usual columns
  empty <- .hpgsea_engine(gmt, stats::setNames(numeric(0), character(0)))
  expect_equal(nrow(empty), 0L)
  expect_named(empty, c("pathway", "pval", "padj", "ES", "NES", "size"))
})

test_that("gene sets with fewer than two ranked genes do not abort the engine", {
  skip_if_not_installed("hpgsea")
  x <- hpgsea_test_ranking()
  gmt <- list(
    OK = x$genes[order(-x$stats)][1:30],
    ONE = x$genes[1],
    OUT = c("NOT_RANKED_A", "NOT_RANKED_B")
  )
  expect_no_error(
    res <- .hpgsea_engine(gmt, x$stats, nperm = 50, seed = 4)
  )
  expect_true(is.na(res$pval[res$pathway == "ONE"]))
  expect_true(is.na(res$pval[res$pathway == "OUT"]))
})

test_that('the "fgsea" gene-set method keeps its name, slot and columns', {
  skip_if_not_installed("hpgsea")
  set.seed(123)
  genes <- paste0("G", 1:120)
  X <- matrix(stats::rnorm(120 * 6), nrow = 120,
    dimnames = list(genes, paste0("S", 1:6)))
  X[1:25, 4:6] <- X[1:25, 4:6] + 1.5
  grp <- factor(c("A", "A", "A", "B", "B", "B"))
  design <- stats::model.matrix(~ 0 + grp)
  rownames(design) <- colnames(X)
  colnames(design) <- levels(grp)
  contr <- matrix(c(-1, 1), nrow = 2, dimnames = list(levels(grp), "B_vs_A"))
  G <- matrix(0L, nrow = 120, ncol = 3,
    dimnames = list(genes, c("UP", "DOWN", "MIXED")))
  G[1:30, "UP"] <- 1L
  G[91:120, "DOWN"] <- 1L
  G[c(5:15, 100:110), "MIXED"] <- 1L
  G <- Matrix::Matrix(G, sparse = TRUE)

  res <- playbase::gset.fitContrastsWithAllMethods(
    gmt = playbase::mat2gmt(G), X = X, G = G, design = design,
    contr.matrix = contr, methods = "fgsea", use.replaid = FALSE, mc.cores = 1
  )
  expect_named(res$meta, "B_vs_A")
  expect_named(res$sig.counts, "fgsea")
  out <- res$outputs$fgsea$B_vs_A
  expect_type(out[["LEADING GENES"]], "list")
  expect_equal(colnames(out), c("score", "p.value", "q.value", "SIZE", "LEADING GENES"))
  expect_identical(rownames(out), colnames(G))
  expect_true(all(vapply(out[["LEADING GENES"]], is.character, logical(1))))
  score_up <- out$score[rownames(out) == "UP" & out$SIZE > 0]
  expect_length(score_up, 1L)
  expect_true(is.finite(score_up) && score_up > 0)
})
