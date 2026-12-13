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

test_that("DE report evidence uses modeled direction, not alphabetical labels", {
  contrast <- "Treatment_vs_Control"
  labels <- c(s1 = "Control", s2 = "Treatment", s3 = "Control",
              s4 = "Treatment", s5 = "Excluded")
  labeled <- matrix(labels, ncol = 1, dimnames = list(names(labels), contrast))
  weights <- makeContrastsFromLabelMatrix(labeled)[c("s4", "s3", "s5", "s1", "s2"), , drop = FALSE]
  pgx <- list(
    datatype = "transcriptomics",
    samples = data.frame(condition = labels, row.names = names(labels)),
    X = matrix(0, nrow = 2, ncol = length(labels)),
    contrasts = labeled,
    model.parameters = list(contr.matrix = weights)
  )
  mx <- data.frame(meta.fx = c(3, -2), meta.q = c(0.001, 0.002),
                   avg.0 = c(2, 4), avg.1 = c(5, 2),
                   fc = I(matrix(c(3, -2), ncol = 1)),
                   q = I(matrix(c(0.001, 0.002), ncol = 1)),
                   row.names = c("MarkerUp", "MarkerDown"))
  slice <- list(meta = setNames(list(mx), contrast))

  evidence <- de_build_report_tables(slice, pgx)
  positive_side <- "Positive: Treatment (n=2); negative: Control (n=2)"
  expect_identical(evidence$data$contrast_summary$modeled_groups, positive_side)
  expect_match(evidence$text, positive_side, fixed = TRUE)
  expect_match(evidence$text, "Do not infer direction from the contrast name", fixed = TRUE)
  expect_match(evidence$text, "avg_positive", fixed = TRUE)
  expect_match(evidence$text, "avg_negative", fixed = TRUE)
  marker <- .de_gene_table(pgx, mx, "up")
  expect_identical(marker$avg_positive, omicsai::omicsai_format_num(5, 3L))
  expect_identical(marker$avg_negative, omicsai::omicsai_format_num(2, 3L))
  expect_match(evidence$text, "Reliable upregulated markers.*MarkerUp.*Reliable downregulated markers.*MarkerDown")
  prompt <- de_assemble_prompt(slice, pgx, list(ntop = 2L))
  expect_match(prompt$system, "first named group means the positive-weight side", fixed = TRUE)
  expect_match(prompt$system, "do not infer the direction of the interaction from pooled logFC", fixed = TRUE)
  expect_match(prompt$board, positive_side, fixed = TRUE)
  expect_identical(unname(evidence$data$cross_contrast[[contrast]]),
                   omicsai::omicsai_format_num(mx$meta.fx, 3L))
  expect_false(grepl("s4+s2 vs s3+s1", evidence$text, fixed = TRUE))

  pgx$model.parameters$contr.matrix <- -weights
  expect_identical(.de_contrast_summary(pgx, slice)$modeled_groups,
                   "Positive: Control (n=2); negative: Treatment (n=2)")
  pgx$model.parameters <- list(
    contr.matrix = matrix(c(1, -1), ncol = 1,
                          dimnames = list(c("Treatment", "Control"), contrast)),
    exp.matrix = weights
  )
  expect_identical(.de_contrast_summary(pgx, slice)$modeled_groups, positive_side)
  pgx$contrasts <- sign(weights)
  unknown <- "Direction unavailable (missing signed weights or named groups)"
  expect_identical(.de_contrast_summary(pgx, slice)$modeled_groups, unknown)
  pgx$contrasts <- labeled
  pgx$model.parameters <- NULL
  expect_identical(.de_contrast_summary(pgx, slice)$modeled_groups, unknown)
})
