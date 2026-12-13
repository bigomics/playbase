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

test_that("pgx.update_wgcna_summaries generates module summaries and titles without ai.ask", {
  captured_configs <- list()
  testthat::local_mocked_bindings(
    omicsai_gen_text = function(template, params = NULL, config = NULL, ...) {
      captured_configs[[length(captured_configs) + 1L]] <<- config
      if (grepl("Create a title describing", template, fixed = TRUE)) {
        return(list(text = "  Immune response regulation  ", metadata = list(usage = list(total_tokens = 10L))))
      }
      list(text = "Summary body text.", metadata = list(usage = list(total_tokens = 50L)))
    },
    .package = "omicsai"
  )

  pgx <- list(
    datatype = "proteomics",
    organism = "Homo sapiens",
    genes = data.frame(symbol = c("TP53", "EGFR"), gene_title = c("p53", "EGFR"),
                       row.names = c("P1", "P2"), stringsAsFactors = FALSE),
    samples = data.frame(group = c("A", "A", "B", "B"), row.names = paste0("S", 1:4)),
    wgcna = list(
      me.genes = list(MEblue = c("P1", "P2"), MEgrey = character(0)),
      datExpr = matrix(c(1, 2, 3, 4, 2, 3, 4, 5), nrow = 4,
                       dimnames = list(paste0("S", 1:4), c("P1", "P2"))),
      datTraits = matrix(c(0, 0, 1, 1), nrow = 4,
                         dimnames = list(paste0("S", 1:4), "trait1")),
      net = list(MEs = matrix(c(1, 2, -1, -2, 0.1, -0.1, 0.2, -0.2), nrow = 4,
                              dimnames = list(paste0("S", 1:4), c("MEblue", "MEgrey"))),
                 colors = c(P1 = "blue", P2 = "blue")),
      gsea = list(MEblue = data.frame()),
      stats = list(moduleMembership = matrix(c(0.9, 0.8), nrow = 2,
                                             dimnames = list(c("P1", "P2"), "MEblue")))
    )
  )

  out <- pgx.update_wgcna_summaries(pgx, ai = list(
    llm_model = "openai:gpt-5.4-mini",
    credentials = function() "test-key",
    timeout_seconds = 60L,
    retries = 1L
  ))

  expect_equal(out$ai$wgcna$extras$MEblue$summary, "Summary body text.")
  expect_equal(out$ai$wgcna$extras$MEblue$title, "Immune response regulation")
  expect_equal(out$ai$wgcna$extras$MEgrey$title, "Immune response regulation")
  expect_true(length(captured_configs) >= 4L)
  expect_equal(omicsai::omicsai_config_get(captured_configs[[length(captured_configs)]], "timeout_seconds"), 60L)
})

test_that("pgx.update_wgcna_summaries preserves existing titles when force=FALSE and respects on_error", {
  calls <- 0L
  testthat::local_mocked_bindings(
    omicsai_gen_text = function(template, params = NULL, config = NULL, ...) {
      calls <<- calls + 1L
      stop("provider down")
    },
    .package = "omicsai"
  )

  pgx <- list(
    datatype = "transcriptomics",
    organism = "Homo sapiens",
    wgcna = list(me.genes = list(MEblue = "G1")),
    ai = list(wgcna = list(extras = list(
      MEblue = list(summary = "existing summary", title = "Existing Title")
    )))
  )

  out <- pgx.update_wgcna_summaries(pgx, ai = list(llm_model = "x", force = FALSE))
  expect_equal(calls, 0L)
  expect_equal(out$ai$wgcna$extras$MEblue$title, "Existing Title")

  expect_error(
    wgcna.create_module_titles(
      pgx$wgcna, model = "x",
      extras = list(MEblue = list(summary = "some summary")),
      ai = list(on_error = "abort")
    ),
    "provider down"
  )
  expect_null(
    wgcna.create_module_titles(
      pgx$wgcna, model = "x",
      extras = list(MEblue = list(summary = "some summary")),
      ai = list(on_error = "skip")
    )
  )
})

test_that("DE report modeled_groups, contrast_context, and avg_first/avg_second match positive-vs-negative contrast direction", {
  ## Contrast Treatment_vs_Control has Treatment (+1) alphabetically AFTER Control (-1).
  samples <- data.frame(
    group = c("Control", "Control", "Treatment", "Treatment"),
    row.names = c("S1", "S2", "S3", "S4"),
    stringsAsFactors = FALSE
  )
  contrasts <- data.frame(
    Treatment_vs_Control = c("Control", "Control", "Treatment", "Treatment"),
    custom_name = c("Control", "Control", "Treatment", "Treatment"),
    row.names = c("S1", "S2", "S3", "S4"),
    stringsAsFactors = FALSE
  )
  cm <- matrix(
    c(-0.5, -0.5, 0.5, 0.5,
      -0.5, -0.5, 0.5, 0.5),
    nrow = 4, ncol = 2,
    dimnames = list(c("S1", "S2", "S3", "S4"), c("Treatment_vs_Control", "custom_name"))
  )

  mx <- data.frame(
    meta.fx = c(3.0, -2.5),
    meta.p  = c(1e-5, 1e-4),
    meta.q  = c(1e-4, 1e-3),
    avg.0   = c(2.0, 9.0),  # Control (-1, second)
    avg.1   = c(5.0, 6.5),  # Treatment (+1, first)
    row.names = c("G_UP", "G_DOWN"),
    stringsAsFactors = FALSE
  )
  mx$fc <- I(matrix(c(3.0, -2.5, 3.0, -2.5), nrow = 2, dimnames = list(NULL, c("limma", "edger"))))
  mx$q  <- I(matrix(c(1e-4, 1e-3, 1e-4, 1e-3), nrow = 2, dimnames = list(NULL, c("limma", "edger"))))

  pgx <- list(
    datatype = "transcriptomics",
    organism = "Homo sapiens",
    X = matrix(0, nrow = 2, ncol = 4, dimnames = list(c("G_UP", "G_DOWN"), c("S1", "S2", "S3", "S4"))),
    samples = samples,
    contrasts = contrasts,
    genes = data.frame(symbol = c("UPGENE", "DOWNGENE"), gene_title = c("Up", "Down"),
                       row.names = c("G_UP", "G_DOWN"), stringsAsFactors = FALSE),
    model.parameters = list(contr.matrix = cm),
    gx.meta = list(meta = list(Treatment_vs_Control = mx))
  )

  expect_equal(
    .ai_report_get(pgx, "contrast_groups", contrast = "Treatment_vs_Control"),
    "Treatment (n=2) vs Control (n=2)"
  )
  ## Even when contrast name has no _vs_, contr.matrix resolves +1 before -1
  expect_equal(
    .ai_report_get(pgx, "contrast_groups", contrast = "custom_name"),
    "Treatment (n=2) vs Control (n=2)"
  )
  ## Fallback without contr.matrix still parses Treatment_vs_Control correctly
  pgx_nocm <- pgx
  pgx_nocm$model.parameters <- NULL
  expect_equal(
    .ai_report_get(pgx_nocm, "contrast_groups", contrast = "Treatment_vs_Control"),
    "Treatment (n=2) vs Control (n=2)"
  )

  ## contrast_context also puts Treatment (+1) before Control (-1)
  ctx_str <- .ai_report_get(pgx, "contrast_context", contrast = "Treatment_vs_Control")
  expect_true(grepl("^Treatment \\(n=2\\):.*\\| Control \\(n=2\\):", ctx_str))

  ## avg_first must be Treatment (avg.1), avg_second must be Control (avg.0)
  up_tbl <- .de_gene_table(pgx, mx, "up", n = 5L)
  expect_equal(up_tbl$gene, "UPGENE")
  expect_equal(as.numeric(up_tbl$avg_first), 5.0)
  expect_equal(as.numeric(up_tbl$avg_second), 2.0)

  down_tbl <- .de_gene_table(pgx, mx, "down", n = 5L)
  expect_equal(down_tbl$gene, "DOWNGENE")
  expect_equal(as.numeric(down_tbl$avg_first), 6.5)
  expect_equal(as.numeric(down_tbl$avg_second), 9.0)

  res <- de_build_report_tables(pgx$gx.meta, pgx)
  expect_equal(res$data$contrast_summary$modeled_groups, "Treatment (n=2) vs Control (n=2)")
  expect_true(grepl("Modeled groups: Treatment \\(n=2\\) vs Control \\(n=2\\)", res$text))
})
