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

test_that(".ai_report_order_groups puts the first contrast side first", {
  expect_equal(
    .ai_report_order_groups("trt:treated_vs_control", c("control", "treated")),
    c("treated", "control")
  )
  # case-insensitive match
  expect_equal(
    .ai_report_order_groups("Treated_vs_Control", c("control", "TREATED")),
    c("TREATED", "control")
  )
  # multi-class first side "a.b"
  expect_equal(
    .ai_report_order_groups("x:a.b_vs_c", c("c", "b", "a")),
    c("b", "a", "c")
  )
  # no "_vs_" -> unchanged
  expect_equal(
    .ai_report_order_groups("treated", c("control", "treated")),
    c("control", "treated")
  )
  # no matching group -> unchanged
  expect_equal(
    .ai_report_order_groups("foo_vs_bar", c("control", "treated")),
    c("control", "treated")
  )
  # degenerate input never errors
  expect_null(.ai_report_order_groups("a_vs_b", NULL))
  expect_equal(.ai_report_order_groups("a_vs_b", character(0)), character(0))
})

test_that(".ai_report_get_contrast_groups reports the numerator group first", {
  cm <- matrix(
    c("control", "control", "control", "treated", "treated", NA),
    ncol = 1L,
    dimnames = list(paste0("s", 1:6), "treated_vs_control")
  )
  pgx <- list(contrasts = cm)
  expect_equal(
    .ai_report_get_contrast_groups(pgx, "treated_vs_control"),
    "treated (n=2) vs control (n=3)"
  )
})

test_that(".de_gene_table maps avg.1 to first group and avg.0 to second", {
  genes <- c("G1", "G2", "G3")
  mx <- data.frame(
    meta.fx = c(1.5, 2.0, -1.0),
    meta.q = c(0.01, 0.02, 0.03),
    avg.0 = c(1.1, 2.2, 3.3),
    avg.1 = c(2.6, 4.2, 2.3),
    row.names = genes
  )
  mx$fc <- matrix(c(1.4, 2.1, -1.2, 1.6, 1.9, -0.8), nrow = 3,
                  dimnames = list(genes, c("m1", "m2")))
  mx$q <- matrix(0.01, nrow = 3, ncol = 2,
                 dimnames = list(genes, c("m1", "m2")))

  tab <- .de_gene_table(list(genes = NULL), mx, "up", n = 12L)
  expect_equal(nrow(tab), 2L)
  ord <- match(tab$gene, genes)
  expect_equal(tab$avg_first, omicsai::omicsai_format_num(mx$avg.1[ord], 3L))
  expect_equal(tab$avg_second, omicsai::omicsai_format_num(mx$avg.0[ord], 3L))
})
