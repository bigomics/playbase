##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

## The hpGSEA engine wrapper keeps the fgsea-style result tables that callers
## of the "fgsea" gene-set method depend on: columns, order, sign, p/q
## semantics, untested sets, one-sided tests and leading-edge genes.

## Unqualified access to the internal engine wrapper, from the installed
## package when the tests run against it, otherwise from R/ of the working
## tree.
## The package namespace first (loaded through .onLoad, which binds hpgsea),
## otherwise R/ sourced with a parent that can resolve the hpgsea import.
.hpgsea_engine <- function(...) {
  if (exists(".hpgsea_engine", envir = asNamespace("playbase"), inherits = FALSE)) {
    get(".hpgsea_engine", envir = asNamespace("playbase"))(...)
  } else {
    e <- new.env(parent = asNamespace("playbase"))
    f <- file.path(testthat::test_path("..", ".."), "R", "gset-hpgsea.R")
    if (!file.exists(f)) skip("the hpGSEA engine is not available")
    sys.source(f, envir = e)
    ## normally bound at load time by the package .onLoad (see R/zzz.R)
    ns <- asNamespace("playbase")
    hpgsea <- if (exists("hpgsea", envir = ns, inherits = FALSE)) {
      get("hpgsea", envir = ns)
    } else {
      get("hpgsea", envir = asNamespace("hpgsea"))
    }
    f <- get(".hpgsea_engine", envir = e)
    environment(f) <- new.env(parent = e)
    assign("hpgsea", hpgsea, envir = environment(f))
    f(...)
  }
}

## the leading-edge helper itself: the installed package, or R/ sourced in
## an environment that binds hpgsea (for the sourced path)
.hpgsea_leading_edge <- function(...) {
  ns <- asNamespace("playbase")
  if (exists(".hpgsea_leading_edge", envir = ns, inherits = FALSE)) {
    return(get(".hpgsea_leading_edge", envir = ns)(...))
  }
  e <- new.env(parent = ns)
  f <- file.path(testthat::test_path("..", ".."), "R", "gset-hpgsea.R")
  if (!file.exists(f)) skip("the hpGSEA engine is not available")
  sys.source(f, envir = e)
  get(".hpgsea_leading_edge", envir = e)(...)
}

hpgsea_test_ranking <- function() {
  set.seed(2024)
  genes <- paste0("G", 1:500)
  stats <- stats::setNames(stats::rnorm(500), genes)
  list(stats = stats, genes = genes)
}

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

test_that("directional-suffix gene names do not disturb sizes", {
  skip_if_not_installed("hpgsea")
  x <- hpgsea_test_ranking()
  gmt <- list(
    TWO = c(x$genes[1], x$genes[2]),
    ONE = x$genes[3],
    SUFFIX = c("ODD;u", x$genes[4:10])
  )
  ## ;u/;d names make hpgsea read a directional set: the engine scrubs them,
  ## keeps ONE untested with size 1, and still tests TWO and SUFFIX
  res <- .hpgsea_engine(gmt, x$stats, nperm = 50, seed = 6)
  expect_equal(res$size[res$pathway == "ONE"], 1L)
  expect_equal(res$size[res$pathway == "TWO"], 2L)
  expect_equal(res$size[res$pathway == "SUFFIX"], 7L)
  expect_true(is.na(res$pval[res$pathway == "ONE"]))
  expect_false(is.na(res$pval[res$pathway == "TWO"]))
})

test_that("leading edge uses the cumulative hit weight", {
  skip_if_not_installed("hpgsea")
  ## unequal weights: the peak must be where the cumulative weight reaches
  ## 100% (last hit), not where a single weight times its index does; from
  ## the earlier review example, on 4 ranked genes so misses exist too
  stats <- stats::setNames(c(50, 40, 10, -100), c("g1", "g2", "g3", "g4"))
  gmt <- list(X = c("g1", "g4"))
  for (dir in c(1, -1)) {
    ref <- gsea_reference(gmt$X, stats, direction = dir)
    le <- .hpgsea_leading_edge(gmt, stats, NES = c(dir))[[1]]
    expect_setequal(le, ref)
  }
  ## g3 (weight 10) last in a set of three: only a cumulative sum reaches
  ## 1.0 at the final hit and puts the leading edge at the top
  stats <- stats::setNames(c(30, 20, 10, -100), c("g1", "g2", "g3", "g4"))
  le <- .hpgsea_leading_edge(list(X = c("g1", "g2", "g3")), stats, NES = 1)[[1]]
  expect_setequal(le, gsea_reference(c("g1", "g2", "g3"), stats, direction = 1))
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

  ## a set that covers every ranked gene: no misses, no NaN leading edge
  allset <- list(ALL = x$genes)
  res_all <- .hpgsea_engine(allset, x$stats, nperm = 100, seed = 5,
    leading_edge = TRUE)
  expect_equal(res_all$size, length(x$genes))
  expect_true(all(vapply(res_all$leadingEdge, is.character, logical(1))))
  expect_false(anyNA(res_all$leadingEdge[[1]]))

  ## untested set -> empty leading edge
  small <- c(UP = list(sorted[1:50]), ONE = list(sorted[1]))
  res2 <- .hpgsea_engine(small, x$stats, nperm = 100, seed = 2,
    leading_edge = TRUE)
  expect_true(all(is.na(res2[res2$pathway == "ONE", c("pval", "padj", "ES", "NES")])))
  expect_length(res2$leadingEdge[[match("ONE", res2$pathway)]], 0)
  ## every leading-edge entry is a character vector, tested or not
  expect_true(all(vapply(res2$leadingEdge, is.character, logical(1))))
})

test_that(".hpgsea_engine handles scoreType, sorting and size limits", {
  skip_if_not_installed("hpgsea")
  x <- hpgsea_test_ranking()
  ## seeded sample() as well: an unseeded set makes the sign checks below
  ## see a different gene set than `pos` and `neg` each run
  set.seed(11)
  gmt <- list("SET%a" = x$genes[order(-x$stats)][1:50],
    "SET b" = sample(x$genes, 40))

  ## one-sided tests: every score carries the sign of the test
  pos <- .hpgsea_engine(gmt, abs(x$stats), nperm = 500, seed = 3,
    scoreType = "pos")
  expect_true(all(pos$NES > 0))
  expect_true(all(pos$ES > 0))

  ## "neg": ES and NES are both negative, whatever the data shows
  absrank <- abs(x$stats)
  neg <- .hpgsea_engine(gmt, absrank, nperm = 500, seed = 3,
    scoreType = "neg")
  expect_true(all(neg$NES < 0))
  expect_true(all(neg$ES < 0))

  ## "std": ES and NES always have the same sign
  std <- .hpgsea_engine(gmt, absrank, nperm = 500, seed = 3)
  keep <- !is.na(std$ES)
  expect_true(all(sign(std$ES[keep]) == sign(std$NES[keep])))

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
  ## untested sets report their number of ranked members, not 0
  expect_equal(res$size[res$pathway == "ONE"], 1L)
  expect_equal(res$size[res$pathway == "OUT"], 0L)
})


test_that("mofa.compute_enrichment aligns GSEA results by gene set", {
  skip_if_not_installed("hpgsea")
  ## gene sets as columns of a genes x sets sparse matrix, prefixed features
  ## across two datatypes, as mofa.compute_enrichment expects
  set.seed(3)
  genes <- paste0("G", 1:150)
  sets <- paste0("SET", 1:4)
  G <- matrix(0L, nrow = 150, ncol = 4, dimnames = list(genes, sets))
  G[1:40, 1] <- 1L
  G[41:90, 2] <- 1L
  G[c(1:10, 100:130), 3] <- 1L
  G[120:150, 4] <- 1L
  GMT <- Matrix::Matrix(G, sparse = TRUE)
  wn <- matrix(stats::rnorm(150 * 2), 150, 2,
    dimnames = list(c(paste0("rna:", genes[1:100]), paste0("prot:", genes[101:150])),
      c("F1", "F2")))
  wn[,"F1"] <- 0
  wn[1:40, "F1"] <- abs(stats::rnorm(40)) + 1 ## first factor: SET1 up
  res <- mofa.compute_enrichment(wn, GMT, ntop = 10)
  expect_named(res, c("table", "NES", "pval", "padj"))
  expect_named(res$table, c("F1", "F2"))
  ## every factor is aligned to the same gene sets, and each table row
  ## belongs to the gene set it describes
  for (k in names(res$table)) {
    expect_setequal(rownames(res$table[[k]]), colnames(GMT))
    expect_identical(res$table[[k]]$pathway, rownames(res$table[[k]]))
  }
  expect_identical(rownames(res$table$F1), rownames(res$table$F2))
  expect_identical(rownames(res$NES), rownames(res$table$F1))
  expect_identical(colnames(res$NES), c("F1", "F2"))
  ## the factor with SET1 at the top must rank SET1 first
  expect_equal(res$table$F1$pathway[which.max(res$table$F1$NES)], "SET1")
})
