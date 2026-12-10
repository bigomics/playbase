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

test_that(".pathways_is_term keeps the user's custom gene sets", {
  terms <- c(
    "GOBP:apoptosis", "HALLMARK:HYPOXIA", "CUSTOM:CUSTOM_AMR_RND_MEXAB_OPRM",
    "TEST:random_geneset.1", "CUSTOMER:x"
  )
  expect_equal(.pathways_is_term(terms), c(TRUE, TRUE, TRUE, FALSE, FALSE))
})

test_that(".pathways_term_matrices keeps one row per term for any shape", {
  meta <- function(fx) {
    data.frame(meta.fx = fx, meta.q = fx / 10, row.names = c("CUSTOM:A", "TEST:x"))
  }
  slice <- list(meta = list(c1 = meta(c(1, 2)), c2 = meta(c(3, 4)), c3 = meta(c(5, 6))))
  one_term <- .pathways_term_matrices(slice, c(TRUE, FALSE))
  expect_equal(dim(one_term$fx), c(1L, 3L))
  expect_equal(dimnames(one_term$q), list("CUSTOM:A", c("c1", "c2", "c3")))
  expect_equal(one_term$fx[1, ], c(c1 = 1, c2 = 3, c3 = 5))

  one_contrast <- .pathways_term_matrices(list(meta = slice$meta[1]), c(TRUE, TRUE))
  expect_equal(dim(one_contrast$fx), c(2L, 1L))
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

test_that(".de_gene_table leaves out group means an older PGX does not store", {
  # Older PGX files keep only meta.fx/meta.p/meta.q/fc/p/q per contrast in
  # gx.meta (no avg.0/avg.1) and title their genes in gene_title.
  features <- c("P1", "P2", "P3")
  methods <- list(features, c("ttest", "limma"))
  mx <- data.frame(
    meta.fx = c(1.5, -0.7, 0.4), meta.p = c(1e-4, 1e-3, 0.2),
    meta.q = c(1e-3, 0.01, 0.3), row.names = features
  )
  mx$fc <- matrix(c(1.4, -0.6, 0.5, 1.6, -0.8, 0.3), 3, dimnames = methods)
  mx$p <- matrix(c(1e-4, 1e-3, 0.2, 1e-4, 1e-3, 0.3), 3, dimnames = methods)
  mx$q <- matrix(c(1e-3, 0.01, 0.3, 1e-3, 0.02, 0.4), 3, dimnames = methods)
  pgx <- list(genes = data.frame(
    symbol = c("A", "B", "C"), gene_title = c("alpha", "beta", "gamma"),
    row.names = features
  ))

  up <- .de_gene_table(pgx, mx, "up", n = 50L)
  expect_equal(up$gene, c("A", "C"))
  expect_equal(up$annotation, c("alpha", "gamma"))
  expect_equal(
    names(up),
    c("gene", "annotation", "logFC", "q", "significant_methods", "sign_agreement")
  )

  mx$avg.0 <- c(5, 6, 7)
  mx$avg.1 <- c(6.5, 5.3, 7.4)
  up <- .de_gene_table(pgx, mx, "up", n = 50L)
  expect_equal(
    names(up),
    c("gene", "annotation", "logFC", "q", "avg_first", "avg_second",
      "significant_methods", "sign_agreement")
  )
  expect_equal(up$avg_first, c("5.000", "7.000"))
})
