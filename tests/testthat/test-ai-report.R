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

test_that(".de_contrast_direction names the +1 and -1 sides, not alphabetical order", {
  # "ctrl" sorts before "trt", so the old table()-ordered "ctrl vs trt" text
  # read as "elevated in ctrl" for a contrast fitted trt - ctrl.
  samples <- data.frame(group = c(rep("trt", 2), rep("ctrl", 2)),
                        row.names = paste0("s", 1:4), stringsAsFactors = FALSE)
  contrasts <- data.frame(c_trt_vs_ctrl = c("trt", "trt", "ctrl", "ctrl"),
                          row.names = rownames(samples), stringsAsFactors = FALSE)
  cm <- matrix(c(1, 1, -1, -1), ncol = 1,
               dimnames = list(rownames(samples), "c_trt_vs_ctrl"))
  pgx <- list(samples = samples, contrasts = contrasts,
              model.parameters = list(contr.matrix = cm))

  txt <- .de_contrast_direction(pgx, "c_trt_vs_ctrl")

  expect_true(grepl("up = trt", txt, fixed = TRUE))
  expect_true(grepl("down = ctrl", txt, fixed = TRUE))
})

test_that(".de_contrast_direction falls back to the plain group listing without a contrast matrix", {
  samples <- data.frame(group = c("a", "b"), row.names = c("s1", "s2"))
  contrasts <- data.frame(c1 = c("a", "b"), row.names = c("s1", "s2"))
  pgx <- list(samples = samples, contrasts = contrasts, model.parameters = list())

  expect_equal(.de_contrast_direction(pgx, "c1"),
               .ai_report_get(pgx, "contrast_groups", contrast = "c1"))
})

test_that(".de_gene_table reports the +1 side average as avg_up", {
  # avg.1 is the contrast's +1 side (where positive logFC is elevated); the
  # table must not call it "second", which flips the stated direction whenever
  # that group sorts after the reference.
  ## slice$meta entries are data.frames (one per contrast) carrying the list
  ## columns .de_gene_table indexes, with the features as row names
  mx <- data.frame(
    meta.fx = c(1.5, -2.0), meta.q = c(0.001, 0.002),
    avg.0 = c(1.0, 9.0), avg.1 = c(5.0, 2.0),
    row.names = c("A", "B")
  )
  mx$fc <- I(matrix(c(1.5, -2.0), ncol = 1, dimnames = list(c("A", "B"), "m")))
  mx$q <- I(matrix(c(0.001, 0.002), ncol = 1, dimnames = list(c("A", "B"), "m")))
  pgx <- list(genes = data.frame(gene = c("A", "B"), symbol = c("A", "B"),
                                 row.names = c("A", "B")))

  up <- .de_gene_table(pgx, mx, "up", n = 5L)
  down <- .de_gene_table(pgx, mx, "down", n = 5L)

  expect_false("avg_first" %in% names(up))
  expect_false("avg_second" %in% names(up))
  expect_equal(up$avg_up, "5.000")
  expect_equal(up$avg_down, "1.000")
  expect_equal(down$avg_up, "2.000")
  expect_equal(down$avg_down, "9.000")
})
