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

test_that("gset.hpgsea.test returns one named row per input gene set", {
  fx <- hpgsea_fixture()
  res <- suppressWarnings(gset.hpgsea.test(fx$stats, fx$gmt, nperm = 500, seed = 1))

  expect_s3_class(res, "data.frame")
  expect_equal(rownames(res), names(fx$gmt))
  expect_named(
    res,
    c("set", "set_size", "ES", "NES", "n_same_sign", "n_as_extreme", "p_value", "adj_p_value", "size"),
    ignore.order = TRUE
  )

  ## sizes count the set genes present in the ranking
  expect_equal(res["UP", "size"], 40L)
  expect_equal(res["ABSENT", "size"], 0L)

  ## sets without genes in the ranking are kept, with NA statistics
  expect_true(all(is.na(res["ABSENT", c("NES", "p_value", "adj_p_value")])))
  rows <- setdiff(rownames(res), c("ABSENT", "SMALL"))
  expect_false(any(is.na(res[rows, "NES"])))
  expect_true(all(res[rows, "p_value"] >= 0 & res[rows, "p_value"] <= 1))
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
  expect_equal(rownames(res), c("SET_A", "SET_B"))
  expect_equal(res$size, c(10L, 10L))
  expect_false(any(is.na(res$NES)))

  ## a constant gene-set column (as in stats.numsig) is a valid gene set
  cmat <- matrix(1, nrow = 6, ncol = 2, dimnames = list(fx$genes[1:6], c("C1", "C2")))
  cres <- suppressWarnings(
    gset.hpgsea.test(stats::setNames(rnorm(6), fx$genes[1:6]), cmat, nperm = 100)
  )
  expect_equal(rownames(cres), c("C1", "C2"))
})

test_that("gset.hpgsea.test degrades gracefully instead of failing", {
  fx <- hpgsea_fixture()
  ## too few genes: an NA row, never an error
  expect_no_error(res <- suppressWarnings(
    gset.hpgsea.test(c(A = 1, B = 2), list(s = c("A", "B")), nperm = 10)
  ))
  expect_equal(nrow(res), 1L)
  expect_true(is.na(res$NES))

  ## an empty list gives an empty table
  expect_no_error(res <- suppressWarnings(gset.hpgsea.test(fx$stats, list(), nperm = 10)))
  expect_equal(nrow(res), 0L)

  ## no set within the size range: an empty table instead of an engine error
  expect_no_error(res <- suppressWarnings(
    gset.hpgsea.test(fx$stats, fx$gmt, nperm = 10, maxSize = 20)
  ))
  expect_equal(nrow(res), 0L)

  ## unnamed gene sets cannot be matched by name: one empty row, no error
  expect_no_error(res <- suppressWarnings(gset.hpgsea.test(fx$stats, unname(fx$gmt), nperm = 10)))
  expect_equal(nrow(res), 1L)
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
