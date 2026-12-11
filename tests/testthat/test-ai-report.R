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

test_that(".de_gene_table maps avg_first to the first contrast group (avg.1)", {
  # mx mirrors slice$meta[[contrast]] from ngs-fit.r: meta/avg columns are
  # per-gene; q and fc are per-gene-per-method matrices.
  mx <- data.frame(
    meta.fx = c(G1 = 2.5, G2 = -3),
    meta.q = c(G1 = 0.01, G2 = 0.02)
  )
  # data.frame columns drop names (as in ngs-fit.r's avg data.frame); keep
  # named copies for the expectations, rows stay in G1, G2 order.
  avg1 <- c(G1 = 7, G2 = 2)
  avg0 <- c(G1 = 1, G2 = 5)
  mx$avg.0 <- unname(avg0)
  mx$avg.1 <- unname(avg1)
  mx$q <- I(matrix(c(0.01, 0.9, 0.02, 0.8), nrow = 2,
                   dimnames = list(c("G1", "G2"), c("edgeR", "limma"))))
  mx$fc <- I(matrix(c(2.5, -1, -3, 1), nrow = 2,
                    dimnames = list(c("G1", "G2"), c("edgeR", "limma"))))

  pgx <- list(genes = NULL)
  up <- .de_gene_table(pgx, mx, "up", n = 12L)
  down <- .de_gene_table(pgx, mx, "down", n = 12L)

  expect_equal(nrow(up), 1L)
  expect_equal(up$gene, "G1")
  # Positive logFC = elevated in the first group named in the contrast, so
  # avg_first must be avg.1 (coefficient > 0 samples) and avg_second avg.0.
  # unname: data.frame columns (and thus the formatted values) are unnamed.
  expect_equal(up$avg_first, unname(omicsai::omicsai_format_num(avg1["G1"], 3L)))
  expect_equal(up$avg_second, unname(omicsai::omicsai_format_num(avg0["G1"], 3L)))
  expect_equal(down$gene, "G2")
  expect_equal(down$avg_first, unname(omicsai::omicsai_format_num(avg1["G2"], 3L)))
  expect_equal(down$avg_second, unname(omicsai::omicsai_format_num(avg0["G2"], 3L)))
})

test_that(".ai_report_get_contrast_groups orders groups as named in the contrast", {
  pgx <- list(contrasts = data.frame(
    tumor_vs_normal = c("tumor", "tumor", "tumor", "normal", "normal"),
    stringsAsFactors = FALSE
  ))

  # table() sorts alphabetically; the contrast name says tumor first.
  expect_equal(
    .ai_report_get_contrast_groups(pgx, "tumor_vs_normal"),
    "tumor (n=3) vs normal (n=2)"
  )
  expect_equal(.ai_report_get_contrast_groups(pgx, "nope"), "-")
})

test_that(".ai_report_get_contrast_groups parses prefixed and suffixed contrast names", {
  # check.names = FALSE keeps the prefix/suffix in the column name intact.
  pgx <- list(contrasts = data.frame(
    "cohort:tumor_vs_normal@batch" = c("normal", "tumor", "tumor", "normal", "tumor"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  ))

  expect_equal(
    .ai_report_get_contrast_groups(pgx, "cohort:tumor_vs_normal@batch"),
    "tumor (n=3) vs normal (n=2)"
  )
})

test_that(".ai_report_get_contrast_groups falls back to alphabetical order", {
  # No "_vs_" in the contrast name.
  pgx <- list(contrasts = data.frame(
    groupA = c("zebra", "zebra", "apple"),
    stringsAsFactors = FALSE
  ))
  expect_equal(
    .ai_report_get_contrast_groups(pgx, "groupA"),
    "apple (n=1) vs zebra (n=2)"
  )

  # "_vs_" present but labels do not match the parsed groups.
  pgx2 <- list(contrasts = data.frame(
    tumor_vs_normal = c("T", "T", "N"),
    stringsAsFactors = FALSE
  ))
  expect_equal(
    .ai_report_get_contrast_groups(pgx2, "tumor_vs_normal"),
    "N (n=1) vs T (n=2)"
  )
})
