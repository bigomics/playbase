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

test_that(".ai_report_get_contrast_groups lists MAIN group first", {
  labels <- c("LumA", "LumA", "Basal", "Basal", "Basal", NA)
  pgx <- list(contrasts = data.frame(LumA_vs_Basal = labels,
                                     row.names = paste0("s", 1:6)))
  expect_equal(.ai_report_get_contrast_groups(pgx, "LumA_vs_Basal"),
               "LumA (n=2) vs Basal (n=3)")

  # prefix and suffix are stripped from the group names
  pgx2 <- list(contrasts = matrix(
    c("Drug", "Drug", "Drug", "Ctrl", "Ctrl", NA), ncol = 1,
    dimnames = list(paste0("s", 1:6), "treat:Drug_vs_Ctrl@time1")))
  expect_equal(
    .ai_report_get_contrast_groups(pgx2, "treat:Drug_vs_Ctrl@time1"),
    "Drug (n=3) vs Ctrl (n=2)"
  )

  # fallback: main group absent from labels -> alphabetical, no error
  pgx3 <- list(contrasts = data.frame(
    X_vs_Y = c("b", "b", "a", NA), row.names = paste0("s", 1:4)))
  expect_equal(.ai_report_get_contrast_groups(pgx3, "X_vs_Y"),
               "a (n=1) vs b (n=2)")
})

test_that(".de_gene_table maps avg.1 to first group and avg.0 to second", {
  genes <- c("G1", "G2", "G3")
  mx <- data.frame(
    meta.fx = c(2, 1, -1), meta.q = c(0.001, 0.01, 0.02),
    avg.0 = c(1.5, 2.5, 3.5), avg.1 = c(7.5, 8.5, 9.5),
    row.names = genes
  )
  mx$fc <- matrix(c(2, 1, -1, 1.8, 0.9, -1.2), nrow = 3,
                  dimnames = list(genes, c("limma", "edger")))
  mx$q <- matrix(c(0.001, 0.01, 0.02, 0.01, 0.2, 0.03), nrow = 3,
                 dimnames = list(genes, c("limma", "edger")))
  pgx <- list(genes = NULL)

  tab <- .de_gene_table(pgx, mx, "up", n = 2)
  expect_equal(nrow(tab), 2L)
  expect_equal(tab$gene, c("G1", "G2"))
  expect_equal(tab$avg_first, omicsai::omicsai_format_num(c(7.5, 8.5), 3L))
  expect_equal(tab$avg_second, omicsai::omicsai_format_num(c(1.5, 2.5), 3L))
})
