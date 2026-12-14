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

test_that(".ai_report_get_contrast_groups puts the first (positive) group first", {
  # Convention: exp.matrix > 0 = first group; logFC > 0 = higher in that group.
  # Name parsing of 'treated_vs_control' must override alphabetical table() order.
  pgx <- list(
    contrasts = data.frame(
      treated_vs_control = c("treated", "treated", "control", "control", "control"),
      stringsAsFactors = FALSE
    )
  )
  expect_equal(
    .ai_report_get_contrast_groups(pgx, "treated_vs_control"),
    "treated (n=2) vs control (n=3)"
  )
})

test_that(".ai_report_get_contrast_groups uses exp.matrix when labels are non-conventional", {
  pgx <- list(
    contrasts = data.frame(
      response = c("zeta", "zeta", "alpha"),
      stringsAsFactors = FALSE,
      row.names = c("s1", "s2", "s3")
    ),
    model.parameters = list(
      exp.matrix = matrix(c(1, 1, -1), ncol = 1,
                          dimnames = list(c("s1", "s2", "s3"), "response"))
    )
  )
  expect_equal(
    .ai_report_get_contrast_groups(pgx, "response"),
    "zeta (n=2) vs alpha (n=1)"
  )

  # Mismatched rownames: exp.matrix must not be used, and since the contrast
  # name 'response' carries no parseable group labels we fall back to
  # alphabetical order.
  pgx$model.parameters$exp.matrix <- matrix(c(1, 1, -1), ncol = 1,
                                            dimnames = list(c("x1", "x2", "x3"),
                                                            "response"))
  expect_equal(
    .ai_report_get_contrast_groups(pgx, "response"),
    "alpha (n=1) vs zeta (n=2)"
  )
})

test_that(".ai_report_get_contrast_groups falls back to alphabetical order", {
  pgx <- list(
    contrasts = data.frame(
      response = c("zeta", "zeta", "alpha"),
      stringsAsFactors = FALSE
    )
  )
  expect_equal(
    .ai_report_get_contrast_groups(pgx, "response"),
    "alpha (n=1) vs zeta (n=2)"
  )
})

test_that(".de_gene_table maps avg.1 to avg_first and avg.0 to avg_second", {
  mx <- data.frame(
    meta.fx = c(2.5, -1.5, 0.5),
    meta.q = c(0.01, 0.02, 0.50),
    avg.0 = c(3.0, 4.0, 1.0),
    avg.1 = c(5.5, 2.5, 1.5),
    stringsAsFactors = FALSE
  )
  mx$fc <- matrix(c(2.4, -1.6, 0.4), ncol = 1,
                  dimnames = list(c("g1", "g2", "g3"), "m1"))
  mx$q <- matrix(c(0.01, 0.02, 0.40), ncol = 1,
                 dimnames = list(c("g1", "g2", "g3"), "m1"))
  rownames(mx) <- c("g1", "g2", "g3")

  pgx <- list()  # no $genes: symbols fall back to feature names

  up <- .de_gene_table(pgx, mx, "up", n = 12L)
  expect_true(nrow(up) >= 1)
  expect_true("g1" %in% up$gene)  # positive meta.fx appears in the up table
  g1 <- up[up$gene == "g1", ]
  # avg.1 (first/positive group) is reported as avg_first, avg.0 as avg_second
  expect_equal(g1$avg_first, "5.500")
  expect_equal(g1$avg_second, "3.000")

  down <- .de_gene_table(pgx, mx, "down", n = 12L)
  g2 <- down[down$gene == "g2", ]
  expect_equal(g2$avg_first, "2.500")
  expect_equal(g2$avg_second, "4.000")
})
