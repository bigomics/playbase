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

test_that(".ai_report_get_contrast_groups orders groups by contrast direction", {
  # table() alone ordered groups alphabetically, which inverts the contrast
  # whenever the positive-weight group sorts second ("control" before
  # "treated") and makes the reported logFC signs flip relative to the
  # contrast-matrix block. The weights are per sample, so they must be averaged
  # onto the per-sample group labels to recover each group's direction.
  pgx <- list(
    contrasts = data.frame(
      treated_vs_control = c("treated", "control", "treated", "control",
                             "treated", "control"),
      row.names = paste0("S", 1:6),
      stringsAsFactors = FALSE
    ),
    model.parameters = list(
      contr.matrix = matrix(c(1, -1, 1, -1, 1, -1), nrow = 6L,
                            dimnames = list(paste0("S", 1:6),
                                            "treated_vs_control"))
    )
  )
  expect_equal(.ai_report_get_contrast_groups(pgx, "treated_vs_control"),
               "treated (n=3) vs control (n=3)")
})

test_that(".ai_report_get_contrast_groups orders multi-group contrasts by weight sign", {
  pgx <- list(
    contrasts = data.frame(
      c1 = c("zebra", "zebra", "apple", "mango"),
      row.names = paste0("S", 1:4),
      stringsAsFactors = FALSE
    ),
    model.parameters = list(
      contr.matrix = matrix(c(2, 1, -1, -1), nrow = 4L,
                            dimnames = list(paste0("S", 1:4), "c1"))
    )
  )
  # positive-weight groups first, then negative; alphabetical would give
  # apple, mango, zebra
  expect_equal(.ai_report_get_contrast_groups(pgx, "c1"),
               "zebra (n=2) vs apple (n=1) vs mango (n=1)")
})

test_that(".ai_report_get_contrast_groups falls back to alphabetical order", {
  pgx <- list(
    contrasts = data.frame(
      c1 = c("zebra", "apple", "zebra", "mango"),
      row.names = paste0("S", 1:4),
      stringsAsFactors = FALSE
    )
  )
  expected <- "apple (n=1) vs mango (n=1) vs zebra (n=2)"
  # no contrast matrix at all
  expect_equal(.ai_report_get_contrast_groups(pgx, "c1"), expected)

  # contrast missing from the matrix column names degrades gracefully
  pgx$model.parameters <- list(contr.matrix = matrix(c(-1, 1), nrow = 4L,
                                                     dimnames = list(paste0("S", 1:4),
                                                                     "other")))
  expect_equal(.ai_report_get_contrast_groups(pgx, "c1"), expected)

  # matrix row names that do not match the samples degrade gracefully
  pgx$model.parameters$contr.matrix <- matrix(c(-1, 1), nrow = 4L,
                                              dimnames = list(c("g1", "g2", "g3", "g4"),
                                                              "c1"))
  expect_equal(.ai_report_get_contrast_groups(pgx, "c1"), expected)
})

test_that(".de_gene_table reports the first named group's mean in avg_first", {
  # mirrors the per-contrast data.frame built by ngs.fitContrastsWithAllMethods:
  # avg is passed positionally, so the nested columns stay flat avg.0/avg.1.
  # avg.1 is the mean of the first named group (positive contrast weights) and
  # avg.0 the second, so avg_first/avg_second must follow that order to match
  # the logFC sign convention.
  meta <- data.frame(fx = c(G1 = 1.5, G2 = -2.0),
                     p = c(0.01, 0.02), q = c(0.001, 0.002))
  avg <- data.frame(avg.0 = c(G1 = 3.0, G2 = 8.0),
                    avg.1 = c(G1 = 9.0, G2 = 2.0))
  rownames(meta) <- c("G1", "G2")
  rownames(avg) <- c("G1", "G2")
  fc <- matrix(c(1.4, -1.9), nrow = 2L,
               dimnames = list(c("G1", "G2"), "limma"))
  mx <- data.frame(meta = meta, avg, fc = I(fc), p = I(fc), q = I(fc))
  rownames(mx) <- c("G1", "G2")

  pgx <- list(genes = NULL)
  up <- .de_gene_table(pgx, mx, "up")
  expect_equal(nrow(up), 1L)
  expect_equal(up$gene, "G1")
  expect_equal(up$avg_first, omicsai::omicsai_format_num(9.0, 3L))
  expect_equal(up$avg_second, omicsai::omicsai_format_num(3.0, 3L))

  down <- .de_gene_table(pgx, mx, "down")
  expect_equal(nrow(down), 1L)
  expect_equal(down$gene, "G2")
  expect_equal(down$avg_first, omicsai::omicsai_format_num(2.0, 3L))
  expect_equal(down$avg_second, omicsai::omicsai_format_num(8.0, 3L))
})
