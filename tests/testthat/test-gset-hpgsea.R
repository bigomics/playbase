##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

## Issue #574: the gene-set method "fgsea" and the result slot "fgsea" are kept
## for callers; only the engine behind them changed, from fgsea to hpGSEA.

#' Helper: small ranked vector and gene sets for the engine tests
hpgsea_test_fixture <- function() {
  set.seed(1)
  genes <- paste0("G", 1:200)
  stats <- stats::rnorm(length(genes))
  names(stats) <- genes

  ## SET_A is strongly enriched at the top of the ranking, SET_B at the bottom,
  ## SET_C is a random set and SET_D is a single gene (below hpGSEA's minimum).
  gmt <- list(
    SET_A = genes[1:30],
    SET_B = genes[171:200],
    SET_C = sample(genes, 40),
    SET_D = genes[1]
  )
  list(stats = stats, gmt = gmt)
}

test_that("gset.hpgsea returns the fgsea columns for every gene set", {
  skip_if_not_installed("hpgsea")
  fix <- hpgsea_test_fixture()

  res <- gset.hpgsea(fix$stats, fix$gmt, nperm = 1000)

  expect_identical(
    colnames(res),
    c("pathway", "pval", "padj", "ES", "NES", "size")
  )
  ## one row per gene set, in the order given, so callers can index by name
  expect_identical(res$pathway, names(fix$gmt))
  expect_type(res$pval, "double")
  expect_type(res$NES, "double")

  ## the enriched sets come out with the expected sign
  expect_gt(res$NES[res$pathway == "SET_A"], 0)
  expect_lt(res$NES[res$pathway == "SET_B"], 0)

  ## hpGSEA cannot test a set of a single gene: the row is kept, untested
  expect_equal(res$size[res$pathway == "SET_D"], 0L)
  expect_true(is.na(res$pval[res$pathway == "SET_D"]))
})

test_that("gset.hpgsea handles a one-sided test and an untestable input", {
  skip_if_not_installed("hpgsea")
  fix <- hpgsea_test_fixture()

  res <- gset.hpgsea(abs(fix$stats), fix$gmt, nperm = 500, alternative = "greater")
  expect_identical(colnames(res), c("pathway", "pval", "padj", "ES", "NES", "size"))
  expect_true(all(res$ES[!is.na(res$ES)] >= 0))

  ## no gene sets at all, and too few ranked genes
  expect_null(gset.hpgsea(fix$stats, list()))
  expect_null(gset.hpgsea(stats::setNames(numeric(2), c("a", "b")), fix$gmt))
})

test_that("the fgsea-shaped wrappers keep fgsea's argument names", {
  skip_if_not_installed("hpgsea")
  fix <- hpgsea_test_fixture()
  fgsea_cols <- c("pathway", "pval", "padj", "ES", "NES", "size")

  res1 <- gset.hpgsea_fgsea(fix$gmt, fix$stats)
  expect_identical(colnames(res1), fgsea_cols)
  expect_identical(res1$pathway, names(fix$gmt))

  res2 <- gset.hpgsea_fgseaSimple(
    fix$gmt, abs(fix$stats), nperm = 1000, scoreType = "pos"
  )
  expect_identical(colnames(res2), fgsea_cols)
  expect_true(all(res2$ES >= 0))

  ## the fgsea argument names still work, including the ones hpGSEA ignores
  res3 <- gset.hpgsea_fgseaSimple(
    fix$gmt, abs(fix$stats), nperm = 1000, minSize = 2, maxSize = 199,
    scoreType = "std", nproc = 1, gseaParam = 1, BPPARAM = NULL
  )
  expect_identical(colnames(res3), fgsea_cols)
  expect_identical(res3$pathway, names(fix$gmt))
})

#' The "fgsea" gene-set method keeps its slot, columns and row order after the
#' engine switch to hpGSEA.
test_that("the fgsea gene-set method keeps its slot and columns", {
  skip_if_not_installed("hpgsea")
  skip_if_not_installed("Matrix")
  set.seed(42)

  genes <- paste0("G", 1:120)
  samples <- paste0("S", 1:6)
  X <- matrix(rnorm(120 * 6), nrow = 120, dimnames = list(genes, samples))
  X[1:20, 4:6] <- X[1:20, 4:6] + 2

  G <- matrix(0L, nrow = 120, ncol = 2, dimnames = list(genes, c("SET_A", "SET_B")))
  G[1:20, "SET_A"] <- 1L
  G[101:120, "SET_B"] <- 1L
  G <- Matrix::Matrix(G, sparse = TRUE)

  res <- playbase::gset.fitContrastsWithAllMethods(
    gmt = playbase::mat2gmt(G), X = X, G = G, design = NULL,
    contr.matrix = matrix(c(-1, 1), nrow = 1,
      dimnames = list("grp", "B_vs_A")),
    methods = "fgsea", use.replaid = FALSE, mc.cores = 1
  )

  expect_named(res$outputs, "fgsea")
  out <- res$outputs$fgsea$B_vs_A$fgsea
  expect_identical(
    colnames(out),
    c("score", "p.value", "q.value", "SIZE")
  )
  expect_identical(rownames(out), c("SET_A", "SET_B"))

  ## the meta table and the significance counts keep the "fgsea" method name
  expect_named(res$meta$B_vs_A, c("meta", "fc", "p", "q"))
  expect_identical(colnames(res$meta$B_vs_A$fc), "fgsea")
  expect_identical(colnames(res$meta$B_vs_A$p), "fgsea")
  expect_named(res$sig.counts, "fgsea")
  expect_identical(rownames(res$timings), "fgsea")
})