##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

test_that(".ai_report_normheadings delegates heading spacing to omicsai", {
  input <- paste(
    "Opening text",
    "## **Discussion**",
    "Discussion text",
    sep = "\n"
  )
  expected <- paste(
    "Opening text",
    "",
    "## **Discussion**",
    "",
    "Discussion text",
    sep = "\n"
  )

  expect_equal(.ai_report_normheadings(input), expected)
})

test_that(".pathways_meta_fx recovers direction when meta.fx is NaN", {
  # Reproduces the GSEA "no enrichment" bug: meta.fx is NaN (member-gene average
  # undefined for sparse/multi-omics sets) while per-method effects exist.
  mx <- list(
    meta.fx = c(GS1 = NaN, GS2 = NaN, GS3 = NaN),
    meta.q  = c(GS1 = 0.001, GS2 = 0.01, GS3 = 0.2),
    fc = matrix(c(1.2, -0.8, NA, 0.9, -1.1, NA), nrow = 3,
                dimnames = list(c("GS1", "GS2", "GS3"), c("gsva", "fgsea")))
  )
  eff <- .pathways_meta_fx(mx, rep(TRUE, 3))

  expect_true(is.finite(eff[["GS1"]]) && eff[["GS1"]] > 0)  # elevated
  expect_true(is.finite(eff[["GS2"]]) && eff[["GS2"]] < 0)  # suppressed
  expect_true(is.nan(eff[["GS3"]]))                         # no per-method fc

  # The report's significance filter now counts sets previously dropped.
  significant <- is.finite(eff) & is.finite(mx$meta.q) & mx$meta.q < 0.05
  expect_equal(sum(significant), 2L)
})

test_that(".pathways_meta_fx leaves finite meta.fx untouched", {
  mx <- list(meta.fx = c(A = 1.5, B = -2.0), fc = NULL)
  expect_equal(.pathways_meta_fx(mx, c(TRUE, TRUE)), c(A = 1.5, B = -2.0))
})

test_that("fitted avg.1/avg.0 follow the first/second named group of a contrast", {
  pgx <- playbase::PGX_CREATE
  cm <- sign(playbase::makeContrastsFromLabelMatrix(
    playbase::contrasts.convertToLabelMatrix(pgx$contrasts, pgx$samples)
  ))
  cm <- cm[, Matrix::colSums(cm == -1) > 0 & Matrix::colSums(cm == 1) > 0, drop = FALSE]
  res <- playbase::compute_testGenes(pgx, cm, test.methods = "ttest.welch")

  contrast <- "act12h_vs_notact"
  mx <- res$gx.meta$meta[[contrast]]
  first <- rownames(cm)[cm[, contrast] > 0]
  second <- rownames(cm)[cm[, contrast] < 0]
  ok <- is.finite(mx$meta.fx) & is.finite(mx$avg.0) & is.finite(mx$avg.1)

  expect_equal(unname(mx$avg.1[ok]),
               unname(rowMeans(res$X[, first, drop = FALSE])[ok]), tolerance = 1e-8)
  expect_equal(unname(mx$avg.0[ok]),
               unname(rowMeans(res$X[, second, drop = FALSE])[ok]), tolerance = 1e-8)
  # and the sign of the effect must follow the group means it is derived from
  expect_equal(sign(mx$avg.1[ok] - mx$avg.0[ok]), sign(mx$meta.fx[ok]))
})
