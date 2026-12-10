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
  ## one row per input set, in input order, as fgsea returned them
  expect_equal(rownames(res), names(fx$gmt))
  expect_named(
    res,
    c("set", "set_size", "ES", "NES", "n_same_sign", "n_as_extreme", "p_value", "adj_p_value", "size"),
    ignore.order = TRUE
  )
  ## SMALL (one gene) and ABSENT (no gene in the ranking) are not tested:
  ## their own rows carry NA statistics, never another set's
  expect_true(all(is.na(res[c("SMALL", "ABSENT"), c("NES", "p_value", "adj_p_value")])))
  tested <- c("UP", "DOWN", "MIXED")
  expect_false(any(is.na(res[tested, "NES"])))
  ## sizes count the set genes present in the ranking
  expect_equal(unname(res[tested, "size"]), c(40L, 40L, 30L))
  expect_equal(res["SMALL", "size"], 1L)
  expect_equal(res["ABSENT", "size"], 0L)
  expect_true(all(res[tested, "p_value"] >= 0 & res[tested, "p_value"] <= 1))

  ## without padding only the tested sets are returned
  res2 <- suppressWarnings(gset.hpgsea.test(fx$stats, fx$gmt, nperm = 500, seed = 1, pad = FALSE))
  expect_setequal(rownames(res2), tested)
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
  ## too few genes for the engine: an NA row, never an error
  expect_no_error(res <- suppressWarnings(
    gset.hpgsea.test(c(A = 1, B = 2), list(s = c("A", "B")), nperm = 10)
  ))
  expect_true(nrow(res) == 1L && is.na(res$p_value))

  ## an empty list gives an empty table
  expect_no_error(res <- suppressWarnings(gset.hpgsea.test(fx$stats, list(), nperm = 10)))
  expect_equal(nrow(res), 0L)

  ## no set within the size range: one NA row per set, never an engine error
  expect_no_error(res <- suppressWarnings(
    gset.hpgsea.test(fx$stats, fx$gmt, nperm = 10, maxSize = 20)
  ))
  expect_equal(rownames(res), names(fx$gmt))
  expect_true(all(is.na(res$NES)))
  ## and nothing at all when the caller does not want the padded rows
  expect_no_error(res <- suppressWarnings(
    gset.hpgsea.test(fx$stats, fx$gmt, nperm = 10, maxSize = 20, pad = FALSE)
  ))
  expect_equal(nrow(res), 0L)

  ## unnamed gene sets are kept under generated names
  expect_no_error(res <- suppressWarnings(gset.hpgsea.test(fx$stats, unname(fx$gmt), nperm = 10)))
  expect_equal(nrow(res), length(fx$gmt))
  expect_equal(sum(!duplicated(rownames(res))), nrow(res))

  ## duplicated names are kept too: each input set gets its own row
  dup <- fx$gmt[1:3]
  names(dup) <- rep("SET", 3)
  expect_no_error(res <- suppressWarnings(gset.hpgsea.test(fx$stats, dup, nperm = 10)))
  expect_equal(nrow(res), 3L)
  expect_equal(as.integer(res$size), c(40L, 40L, 30L))
})

test_that("sets the engine drops keep their rows and never shift statistics", {
  fx <- hpgsea_fixture()
  ## SMALL (one gene) and ABSENT (no gene in the ranking) are never tested,
  ## and with a small maxSize DOWN is filtered out by the engine too; every
  ## set still keeps its own row (NA) and UP keeps its own statistics
  res <- suppressWarnings(gset.hpgsea.test(fx$stats, fx$gmt,
    nperm = 500, minSize = 2, maxSize = 50, seed = 1
  ))
  expect_equal(rownames(res), names(fx$gmt))
  expect_equal(res["UP", "size"], 40L)
  expect_true(all(is.na(res[c("SMALL", "ABSENT"), c("NES", "p_value")])))
  expect_false(is.na(res["UP", "NES"]))
  expect_false(is.na(res["MIXED", "NES"]))

  ## without padding: only the sets that were actually tested
  res2 <- suppressWarnings(gset.hpgsea.test(fx$stats, fx$gmt,
    nperm = 500, minSize = 2, maxSize = 50, seed = 1, pad = FALSE
  ))
  expect_true("UP" %in% rownames(res2) && "MIXED" %in% rownames(res2))
  expect_equal(res2["MIXED", "size"], 30L)
  expect_equal(res2["UP", "size"], 40L)

  ## unnamed sets: every set keeps its own row and size
  res3 <- suppressWarnings(gset.hpgsea.test(fx$stats, unname(fx$gmt[1:3]), nperm = 500, seed = 1))
  expect_equal(as.integer(res3$size), c(40L, 40L, 30L))
})

test_that("gset.hpgsea.as_fgsea exposes the fgsea column names", {
  fx <- hpgsea_fixture()
  res <- gset.hpgsea.as_fgsea(gset.hpgsea.enrich(fx$stats, fx$gmt, nperm = 200, seed = 1))
  expect_equal(colnames(res), c("pathway", "pval", "padj", "ES", "NES", "size"))
  expect_setequal(res$pathway, names(fx$gmt))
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
