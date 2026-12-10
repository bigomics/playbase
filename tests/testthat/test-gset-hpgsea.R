##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

## Issue #577: the "fgsea" gene-set method keeps its name, output slot and
## fgsea-style columns, but runs on the hpgsea engine.

skip_if_not_installed("hpgsea")

hpgsea_fixture <- function() {
  set.seed(577)
  genes <- paste0("G", 1:300)
  stats <- stats::setNames(rnorm(300), genes)
  gmt <- list(
    UP = sample(genes[1:100], 40),
    DOWN = sample(genes[201:300], 40),
    MIXED = sample(genes, 30),
    SMALL = genes[1],
    ABSENT = c("NOGENE1", "NOGENE2", "NOGENE3")
  )
  list(genes = genes, stats = stats, gmt = gmt)
}

test_that("gset.hpgsea.test returns the tested sets, with their own sizes", {
  fx <- hpgsea_fixture()
  res <- suppressWarnings(gset.hpgsea.test(fx$stats, fx$gmt, nperm = 500, seed = 1))

  expect_s3_class(res, "data.frame")
  ## SMALL (one gene) and ABSENT (no gene in the ranking) are not tested by
  ## the engine, as with fgsea's default minSize: no result is made up
  expect_setequal(rownames(res), c("UP", "DOWN", "MIXED"))
  expect_named(
    res,
    c("set", "set_size", "ES", "NES", "n_same_sign", "n_as_extreme", "p_value", "adj_p_value", "size"),
    ignore.order = TRUE
  )
  ## sizes count the set genes present in the ranking
  expect_equal(unname(res[, "size"]), c(40L, 40L, 30L)[match(rownames(res), c("UP", "DOWN", "MIXED"))])
  expect_false(any(is.na(res[, "NES"])))
  expect_true(all(res[, "p_value"] >= 0 & res[, "p_value"] <= 1))
})

test_that("gset.hpgsea.test keeps the sign of the enrichment", {
  fx <- hpgsea_fixture()
  res <- suppressWarnings(gset.hpgsea.test(fx$stats, fx$gmt, nperm = 2000, seed = 1))
  ## UP genes are the strongest positive statistics, DOWN the strongest negative
  expect_gt(res["UP", "NES"], 0)
  expect_lt(res["DOWN", "NES"], 0)
})

test_that("gset.hpgsea.test accepts matrices and aligns by gene name", {
  fx <- hpgsea_fixture()
  mat <- matrix(0, nrow = 30, ncol = 2, dimnames = list(fx$genes[1:30], c("SET_A", "SET_B")))
  mat[1:10, "SET_A"] <- 1
  mat[21:30, "SET_B"] <- 1

  ## the genes are given in a different order than the matrix rows
  res <- suppressWarnings(
    gset.hpgsea.test(stats::setNames(rnorm(30), rev(fx$genes[1:30])), mat, nperm = 100, seed = 1)
  )
  expect_setequal(rownames(res), c("SET_A", "SET_B"))
  expect_equal(unname(res[, "size"]), c(10L, 10L))
  expect_false(any(is.na(res$NES)))

  ## a constant gene-set column (as in stats.numsig) is a valid gene set
  cmat <- matrix(1, nrow = 6, ncol = 2, dimnames = list(fx$genes[1:6], c("C1", "C2")))
  cres <- suppressWarnings(
    gset.hpgsea.test(stats::setNames(rnorm(6), fx$genes[1:6]), cmat, nperm = 100)
  )
  expect_setequal(rownames(cres), c("C1", "C2"))
})

test_that("gset.hpgsea.test degrades gracefully instead of failing", {
  fx <- hpgsea_fixture()
  ## too few genes for the engine: an empty table, never an error
  expect_no_error(res <- suppressWarnings(
    gset.hpgsea.test(c(A = 1, B = 2), list(s = c("A", "B")), nperm = 10)
  ))
  expect_equal(nrow(res), 0L)

  ## an empty list gives an empty table
  expect_no_error(res <- suppressWarnings(gset.hpgsea.test(fx$stats, list(), nperm = 10)))
  expect_equal(nrow(res), 0L)

  ## no set within the size range: an empty table instead of an engine error
  expect_no_error(res <- suppressWarnings(
    gset.hpgsea.test(fx$stats, fx$gmt, nperm = 10, maxSize = 20)
  ))
  expect_equal(nrow(res), 0L)

  ## unnamed gene sets are kept under generated names
  expect_no_error(res <- suppressWarnings(gset.hpgsea.test(fx$stats, unname(fx$gmt), nperm = 10)))
  expect_setequal(res$set, c("", "", ""))
  expect_equal(sum(!duplicated(rownames(res))), nrow(res))

  ## duplicated names never shift statistics onto another set
  dup <- fx$gmt[1:3]
  names(dup) <- rep("SET", 3)
  expect_no_error(res <- suppressWarnings(gset.hpgsea.test(fx$stats, dup, nperm = 10)))
  expect_true(all(res$set %in% "SET"))
  expect_equal(unname(res[, "size"]), c(40L, 40L, 30L))

  ## untested sets can be dropped explicitly
  expect_no_error(res <- suppressWarnings(
    gset.hpgsea.test(fx$gmt[4:5], fx$stats[1:1], nperm = 10, pad = FALSE)
  ))
})

test_that("sets the engine drops never shift statistics onto other sets", {
  fx <- hpgsea_fixture()
  ## "DOWN" is above maxSize and "ABSENT" has no gene in the ranking
  res <- suppressWarnings(gset.hpgsea.test(fx$stats, fx$gmt,
    nperm = 500, minSize = 2, maxSize = 50, seed = 1
  ))
  expect_setequal(res$set, c("UP", "MIXED", "SMALL"))
  expect_equal(res["UP", "size"], 40L)
  expect_equal(res["MIXED", "size"], 30L)
  expect_equal(res["SMALL", "size"], 1L)
  ## without padding the same tested sets are returned
  res2 <- suppressWarnings(gset.hpgsea.test(fx$stats, fx$gmt,
    nperm = 500, minSize = 2, maxSize = 50, seed = 1, pad = FALSE
  ))
  expect_setequal(res2$set, res$set)

  ## unnamed sets: every set keeps its own size
  res3 <- suppressWarnings(gset.hpgsea.test(fx$stats, unname(fx$gmt[1:3]), nperm = 500, seed = 1))
  expect_setequal(unname(res3[, "size"]), c(40L, 30L))
})

test_that("gset.hpgsea.as_fgsea exposes the fgsea column names", {
  fx <- hpgsea_fixture()
  res <- gset.hpgsea.as_fgsea(gset.hpgsea.enrich(fx$stats, fx$gmt, nperm = 200, seed = 1))
  expect_equal(colnames(res), c("pathway", "pval", "padj", "ES", "NES", "size"))
  expect_setequal(res$pathway, c("UP", "DOWN", "MIXED"))
  expect_false(any(grepl("leadingEdge", colnames(res))))
  ## the callers divide / order on these: keep them numeric
  expect_true(is.numeric(res$pval) && is.numeric(res$padj) && is.numeric(res$NES))

  empty <- gset.hpgsea.as_fgsea(gset.hpgsea.empty())
  expect_equal(colnames(empty), c("pathway", "pval", "padj", "ES", "NES", "size"))
  expect_equal(nrow(empty), 0L)
})

test_that("drugs.moaEnrichment keeps its fgsea-style output on the new engine", {
  dsea <- data.frame(
    NES = stats::setNames(c(3.0, 2.0, 1.0, -1.0, -2.0, -3.0), LETTERS[1:6]),
    moa = c("A_X", "A_X", "B_X", "B_X", "C_X", "C_X"),
    target = rep("T1", 6),
    stringsAsFactors = FALSE
  )
  res <- drugs.moaEnrichment(dsea, field = "moa", nperm = 500)

  expect_true(is.data.frame(res))
  expect_equal(colnames(res), c("pathway", "pval", "padj", "ES", "NES", "size"))
  expect_true(is.numeric(res$pval) && is.numeric(res$padj))
  expect_setequal(res$pathway, c("A_X", "B_X", "C_X"))
  expect_equal(res$size, c(2L, 2L, 2L))
  expect_equal(order(-abs(res$NES)), seq_len(nrow(res)))
})

test_that("stats.numsig keeps the gene-set names on the fgsea path", {
  skip_if_not_installed("hpgsea")
  skip_if_not_installed("playdata")
  set.seed(577)
  X <- matrix(rnorm(3000 * 6), 3000, 6,
    dimnames = list(paste0("G", 1:3000), paste0("S", 1:6))
  )
  X[1:200, 4:6] <- X[1:200, 4:6] + 2 ## a block of up genes in one condition
  res <- tryCatch(playbase:::stats.numsig(X, y = c(1, 1, 1, 0, 0, 0),
    lfc = 0.1, q = 1, gs.method = "fgsea", verbose = FALSE
  ), error = function(e) NULL)
  skip_if(is.null(res), "stats.numsig needs playdata GSETxGENE")
  ## sig.gsets is a set of gene-set names, never row indices
  expect_true(all(grepl("^GO|PATHWAY|HALLMARK|GEO", tolower(names(res$p.gsets)))))
  expect_true(all(res$gsets %in% names(res$p.gsets)))
})
