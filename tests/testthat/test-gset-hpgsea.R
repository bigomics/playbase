##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

## Issue #574: the "fgsea" gene-set method is computed with the hpgsea
## engine through the internal adapter playbase:::pgx.gseaEnrichment(),
## which must keep the fgsea result interface (columns, sign of NES, one
## row per gene set).

hpgsea_fixture <- function() {
  set.seed(123)
  genes <- paste0("G", 1:600)
  stats <- rnorm(600)
  names(stats) <- genes
  stats[1:40] <- stats[1:40] + 2 ## shifted up
  stats[561:600] <- stats[561:600] - 2 ## shifted down
  list(
    stats = stats,
    gene_sets = list(
      SET_UP = genes[1:40],
      SET_DN = genes[561:600],
      SET_NULL = genes[201:250]
    )
  )
}

test_that("pgx.gseaEnrichment returns the fgsea result columns", {
  skip_if_not_installed("hpgsea")
  fx <- hpgsea_fixture()

  res <- playbase:::pgx.gseaEnrichment(fx$gene_sets, fx$stats, nperm = 1000)

  expect_s3_class(res, "data.frame")
  expect_named(
    res,
    c("pathway", "pval", "padj", "ES", "NES", "size", "leadingEdge", "stat")
  )
  expect_equal(nrow(res), length(fx$gene_sets))
  expect_setequal(res$pathway, names(fx$gene_sets))
  expect_type(res$size, "integer")
  expect_true(all(res$size == vapply(fx$gene_sets, length, integer(1))))
  expect_true(all(res$pval >= 0 & res$pval <= 1))
  expect_true(all(res$padj >= res$pval - 1e-12))
  ## leading edge genes are not produced by hpgsea: the column is kept empty
  expect_type(res$leadingEdge, "list")
  expect_true(all(vapply(res$leadingEdge, length, integer(1)) == 0))
})

test_that("pgx.gseaEnrichment keeps the sign and meaning of NES", {
  skip_if_not_installed("hpgsea")
  fx <- hpgsea_fixture()

  res <- playbase:::pgx.gseaEnrichment(fx$gene_sets, fx$stats, nperm = 1000)
  nes <- stats::setNames(res$NES, res$pathway)

  ## an up-shifted set ranks to the top (NES > 0), a down-shifted set to the
  ## bottom (NES < 0)
  expect_gt(nes[["SET_UP"]], 0)
  expect_lt(nes[["SET_DN"]], 0)
  expect_gt(nes[["SET_UP"]], nes[["SET_NULL"]])
  ## results are ordered by p-value
  expect_false(is.unsorted(res$pval))
})

test_that("pgx.gseaEnrichment keeps one row per gene set", {
  skip_if_not_installed("hpgsea")
  fx <- hpgsea_fixture()
  fx$gene_sets$SET_ABSENT <- c("NOT_A_GENE_1", "NOT_A_GENE_2")
  fx$gene_sets$SET_SINGLE <- names(fx$stats)[1]

  res <- playbase:::pgx.gseaEnrichment(fx$gene_sets, fx$stats, nperm = 1000)

  ## untestable sets are dropped (as fgsea drops minSize sets)
  expect_setequal(res$pathway, c("SET_UP", "SET_DN", "SET_NULL"))
  expect_false(any(c("SET_ABSENT", "SET_SINGLE") %in% res$pathway))

  ## the same input keeps the same rows (the permutation is random, so the
  ## p-value order may differ between runs)
  res2 <- playbase:::pgx.gseaEnrichment(fx$gene_sets, fx$stats, nperm = 1000)
  expect_equal(names(res), names(res2))
  expect_setequal(res$pathway, res2$pathway)

  ## the engine does not consume (or leak) the caller's RNG stream
  set.seed(7)
  rng_before <- stats::runif(1)
  set.seed(7)
  invisible(playbase:::pgx.gseaEnrichment(fx$gene_sets, fx$stats, nperm = 100))
  expect_equal(stats::runif(1), rng_before)
})

test_that("pgx.gseaEnrichment handles duplicated and missing ranks", {
  skip_if_not_installed("hpgsea")
  fx <- hpgsea_fixture()
  stats <- fx$stats
  names(stats)[1:3] <- names(stats)[1] ## duplicated gene names
  stats[10] <- NA

  expect_no_error(
    res <- playbase:::pgx.gseaEnrichment(fx$gene_sets[1:2], stats, nperm = 100)
  )
  expect_setequal(res$pathway, c("SET_UP", "SET_DN"))

  ## too few ranked genes: nothing can be scored, no error, empty result
  expect_no_error(
    res2 <- playbase:::pgx.gseaEnrichment(fx$gene_sets[1:2], fx$stats[1:5], nperm = 100)
  )
  expect_equal(nrow(res2), 0L)
  expect_equal(names(res2), names(res))

  ## empty input
  expect_equal(nrow(playbase:::pgx.gseaEnrichment(list(), fx$stats)), 0L)
  expect_equal(nrow(playbase:::pgx.gseaEnrichment(fx$gene_sets, NULL)), 0L)
})

test_that("the fgsea method of gset.fitContrastsWithAllMethods uses the adapter", {
  skip_if_not_installed("hpgsea")
  set.seed(42)
  genes <- paste0("G", 1:200)
  X <- matrix(
    rnorm(200 * 6), nrow = 200, ncol = 6,
    dimnames = list(genes, paste0("S", 1:6))
  )
  X[1:30, 3:6] <- X[1:30, 3:6] + 2
  X[101:140, 5:6] <- X[101:140, 5:6] - 1.5
  gmt <- list(SET_A = genes[1:40], SET_C = genes[101:160], SET_D = genes[165:199])
  G <- playbase::gmt2mat(gmt, bg = genes, sparse = TRUE)
  grp <- factor(c("A", "A", "B", "B", "C", "C"))
  design <- model.matrix(~ 0 + grp)
  rownames(design) <- colnames(X)
  colnames(design) <- levels(grp)
  contr.matrix <- matrix(
    c(-1, 1, 0, -1, 0, 1), nrow = 3, ncol = 2,
    dimnames = list(levels(grp), c("B_vs_A", "C_vs_A"))
  )

  res <- suppressMessages(gset.fitContrastsWithAllMethods(
    gmt = gmt, X = X, G = G, design = design, contr.matrix = contr.matrix,
    methods = "fgsea", mc.cores = 1
  ))

  expect_named(res$outputs, "fgsea")
  expect_true(all(c("B_vs_A", "C_vs_A") %in% names(res$outputs$fgsea)))
  out <- res$outputs$fgsea$B_vs_A
  expect_named(out, c("score", "p.value", "q.value", "SIZE", "LEADING GENES"))
  expect_equal(rownames(out), names(gmt))
  expect_equal(unname(out$SIZE), c(40, 60, 35))
  expect_false(any(is.na(out$score)))
  ## SET_A is up in B and SET_C down: the sign of the score follows
  expect_gt(out["SET_A", "score"], 0)
  expect_lt(out["SET_C", "score"], 0)
  expect_named(res$sig.counts, "fgsea")

  ## ... and every other method keeps running next to it
  res2 <- suppressMessages(gset.fitContrastsWithAllMethods(
    gmt = gmt, X = X, G = G, design = design, contr.matrix = contr.matrix,
    methods = c("fisher", "camera", "fgsea"), mc.cores = 1
  ))
  expect_setequal(names(res2$sig.counts), c("fisher", "camera", "fgsea"))
  expect_equal(rownames(res2$outputs$fgsea$B_vs_A), names(gmt))
})
