## Regression tests for bugs fixed in the "wgcna improvements" PR:
## - wgcna.getTopMEfeatures lost gene names on colSds(), breaking sortby="sd"
## - wgcna.plotModuleTrajectory crashed when the default/user start or end
##   module fell outside the selected `k` (most commonly MEgrey)

test_that("wgcna.getTopMEfeatures sorts by sd using gene names, not position", {
  genes <- paste0("g", 1:4)
  colors <- c("blue", "blue", "blue", "blue")
  names(colors) <- genes

  ## columns (genes) have deliberately different spreads, in an order that
  ## does NOT match the sd ranking, so a names-lost regression would be caught
  datExpr <- matrix(
    c(1, 1, 1, 1,
      2, 2, 2, 2,
      1, 5, 1, 1,
      9, 2, 8, 1),
    nrow = 4, byrow = TRUE
  )
  colnames(datExpr) <- genes

  M <- matrix(0.5, nrow = 4, ncol = 1, dimnames = list(genes, "MEblue"))
  wgcna <- list(net = list(colors = colors), datExpr = datExpr, stats = list(moduleMembership = M))

  top <- wgcna.getTopMEfeatures(wgcna, n = 4, sortby = "sd")

  sdx <- matrixStats::colSds(datExpr)
  names(sdx) <- colnames(datExpr)
  expected_order <- names(sort(-sdx))

  expect_equal(top[["MEblue"]], expected_order)
})

test_that("wgcna.plotModuleTrajectory default start skips grey even when it is the largest module", {
  set.seed(1)
  MEs <- matrix(rnorm(4 * 6), nrow = 6, ncol = 4)
  colnames(MEs) <- c("MEgrey", "MEblue", "MEyellow", "MEturquoise")
  rownames(MEs) <- paste0("s", 1:6)
  colors <- c(rep("grey", 20), rep("blue", 3), rep("yellow", 2), rep("turquoise", 1))
  wgcna <- list(net = list(MEs = MEs, colors = colors))

  ee <- wgcna.plotModuleTrajectory(wgcna, start = NULL, plot = FALSE)

  expect_false("MEgrey" %in% ee)
  expect_true(all(ee %in% c("MEblue", "MEyellow", "MEturquoise")))
})

test_that("wgcna.plotModuleTrajectory accepts plain color names in k, not just ME-prefixed", {
  set.seed(1)
  MEs <- matrix(rnorm(4 * 6), nrow = 6, ncol = 4)
  colnames(MEs) <- c("MEgrey", "MEblue", "MEyellow", "MEturquoise")
  rownames(MEs) <- paste0("s", 1:6)
  colors <- c(rep("grey", 20), rep("blue", 3), rep("yellow", 2), rep("turquoise", 1))
  wgcna <- list(net = list(MEs = MEs, colors = colors))

  ee <- wgcna.plotModuleTrajectory(wgcna, start = "MEblue", k = c("blue", "yellow"), plot = FALSE)
  expect_setequal(ee, c("MEblue", "MEyellow"))
})

test_that("wgcna.plotModuleTrajectory errors clearly instead of an opaque matrix error when k leaves <2 modules", {
  set.seed(1)
  MEs <- matrix(rnorm(4 * 6), nrow = 6, ncol = 4)
  colnames(MEs) <- c("MEgrey", "MEblue", "MEyellow", "MEturquoise")
  rownames(MEs) <- paste0("s", 1:6)
  colors <- c(rep("grey", 20), rep("blue", 3), rep("yellow", 2), rep("turquoise", 1))
  wgcna <- list(net = list(MEs = MEs, colors = colors))

  expect_error(
    wgcna.plotModuleTrajectory(wgcna, start = NULL, k = "typo_module", plot = FALSE),
    "need at least 2 valid modules"
  )
})

test_that("wgcna.plotModuleTrajectory can be called without start at all", {
  set.seed(1)
  MEs <- matrix(rnorm(4 * 6), nrow = 6, ncol = 4)
  colnames(MEs) <- c("MEgrey", "MEblue", "MEyellow", "MEturquoise")
  rownames(MEs) <- paste0("s", 1:6)
  colors <- c(rep("grey", 20), rep("blue", 3), rep("yellow", 2), rep("turquoise", 1))
  wgcna <- list(net = list(MEs = MEs, colors = colors))

  ## start has no default in R unless the signature gives it one -- this must
  ## not error with "argument \"start\" is missing, with no default"
  ee <- wgcna.plotModuleTrajectory(wgcna, plot = FALSE)
  expect_false("MEgrey" %in% ee)
})

test_that("wgcna.plotModuleTrajectory with end does not distort the non-rho layout", {
  set.seed(1)
  MEs <- matrix(rnorm(4 * 6), nrow = 6, ncol = 4)
  colnames(MEs) <- c("MEgrey", "MEblue", "MEyellow", "MEturquoise")
  rownames(MEs) <- paste0("s", 1:6)
  colors <- c(rep("grey", 20), rep("blue", 3), rep("yellow", 2), rep("turquoise", 1))
  wgcna <- list(net = list(MEs = MEs, colors = colors))

  ## the layout positions (passed to plot()) must come from the UNMODIFIED
  ## distance matrix, not the one forced-to-999 for the TSP "end" constraint
  ME <- t(MEs)[c("MEblue", "MEyellow", "MEturquoise"), ]
  expected_pos <- svd(dist(ME))$u[, 1:2]

  captured <- NULL
  testthat::local_mocked_bindings(
    plot.default = function(x, ...) {
      captured <<- x
      graphics::plot.new()
      graphics::plot.window(range(x[, 1]), range(x[, 2]))
    },
    .package = "graphics"
  )
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  wgcna.plotModuleTrajectory(wgcna, start = "MEblue", end = "MEyellow",
                              posmat = "dist", plot = TRUE)

  expect_equal(unname(captured), unname(expected_pos))
})

test_that("wgcna.plotModuleTrajectory errors clearly when start/end is not in the selected modules", {
  set.seed(1)
  MEs <- matrix(rnorm(4 * 6), nrow = 6, ncol = 4)
  colnames(MEs) <- c("MEgrey", "MEblue", "MEyellow", "MEturquoise")
  rownames(MEs) <- paste0("s", 1:6)
  colors <- c(rep("grey", 20), rep("blue", 3), rep("yellow", 2), rep("turquoise", 1))
  wgcna <- list(net = list(MEs = MEs, colors = colors))

  expect_error(
    wgcna.plotModuleTrajectory(wgcna, start = "MEgrey", plot = FALSE),
    "not found among selected modules"
  )
  expect_error(
    wgcna.plotModuleTrajectory(wgcna, start = "MEblue", end = "MEgrey", plot = FALSE),
    "not found among selected modules"
  )
})

test_that("wgcna.create_module_titles picks up the extras passed in, not a hardcoded slot", {
  ## mock the omicsai backend the titles really call: the old test mocked a
  ## local ai.ask() stub, which hid the bug that no such function exists
  testthat::local_mocked_bindings(
    .wgcna_title_ask = function(q, model) paste("title for:", q)
  )

  extras <- list(MEblue = list(summary = "blue module summary"))
  desc <- wgcna.create_module_titles(list(), model = "x", extras = extras, from = "extras")

  expect_equal(names(desc), "MEblue")
  expect_true(grepl("blue module summary", desc[["MEblue"]]))
})

test_that("wgcna.create_module_titles skips a module whose title request fails", {
  ## regression for pgx.update_wgcna_summaries throwing: titles are decorative,
  ## so a failing LLM request must drop the title, never the whole call or a NA
  testthat::local_mocked_bindings(
    .wgcna_title_ask = function(q, model) {
      if (grepl("yellow", q)) return("")
      paste("title for:", q)
    }
  )

  extras <- list(MEblue = list(summary = "blue summary"),
                 MEyellow = list(summary = "yellow summary"))
  desc <- wgcna.create_module_titles(list(), model = "x", extras = extras,
                                     from = "extras")

  ## a failed title is "" (dropped by .wgcna_attach_titles), never NA
  expect_equal(names(desc), c("MEblue", "MEyellow"))
  expect_true(nzchar(desc[["MEblue"]]))
  expect_equal(desc[["MEyellow"]], "")
  expect_false(anyNA(desc))
})

test_that("pgx.update_wgcna_summaries no longer errors at the title step", {
  ## Regression for "could not find function ai.ask": the title loop called a
  ## helper that does not exist in playbase, which aborted every run.
  MEs <- matrix(rnorm(4 * 6), nrow = 6)
  colnames(MEs) <- c("MEgrey", "MEblue", "MEyellow", "MEturquoise")
  rownames(MEs) <- paste0("s", 1:6)
  colors <- c(rep("grey", 6), rep("blue", 3), rep("yellow", 2), rep("turquoise", 1))
  wgcna <- list(
    net = list(MEs = MEs, colors = colors, labels = paste0("ME", colors)),
    me.genes = list(MEgrey = paste0("g", 1:6), MEblue = paste0("g", 7:9),
                    MEyellow = paste0("g", 10:11), MEturquoise = "g12"),
    stats = list(membership = matrix(0, nrow = 12, ncol = 4,
                  dimnames = list(paste0("g", 1:12), colnames(MEs))))
  )
  pgx <- list(wgcna = wgcna,
              genes = data.frame(gene = paste0("g", 1:12),
                                 symbol = paste0("g", 1:12)),
              datatype = "transcriptomics", organism = "human")

  testthat::local_mocked_bindings(
    .ai_report_run_prompt = function(bp, ai) {
      list(report = "a module summary", prompt = "p", usage = NULL)
    },
    .wgcna_title_ask = function(q, model) "a short title"
  )

  out <- pgx.update_wgcna_summaries(pgx, list(llm_model = "x"))

  expect_equal(names(out$ai$wgcna$extras), names(wgcna$me.genes))
  titles <- vapply(out$ai$wgcna$extras,
                   function(e) e$title %||% NA_character_, character(1))
  expect_equal(unname(titles), rep("a short title", 4))
})

test_that("pgx.update_wgcna_summaries leaves a module titleless when its title request fails", {
  ## titles are decorative: a provider outage must drop the title, not the
  ## summaries and never store an NA title on the extras entry
  MEs <- matrix(rnorm(4 * 6), nrow = 6)
  colnames(MEs) <- c("MEgrey", "MEblue", "MEyellow", "MEturquoise")
  rownames(MEs) <- paste0("s", 1:6)
  colors <- c(rep("grey", 6), rep("blue", 3), rep("yellow", 2), rep("turquoise", 1))
  wgcna <- list(
    net = list(MEs = MEs, colors = colors, labels = paste0("ME", colors)),
    me.genes = list(MEgrey = paste0("g", 1:6), MEblue = paste0("g", 7:9),
                    MEyellow = paste0("g", 10:11), MEturquoise = "g12"),
    stats = list(membership = matrix(0, nrow = 12, ncol = 4,
                  dimnames = list(paste0("g", 1:12), colnames(MEs))))
  )
  pgx <- list(wgcna = wgcna,
              genes = data.frame(gene = paste0("g", 1:12),
                                 symbol = paste0("g", 1:12)),
              datatype = "transcriptomics", organism = "human")

  testthat::local_mocked_bindings(
    .ai_report_run_prompt = function(bp, ai) {
      list(report = "a module summary", prompt = "p", usage = NULL)
    },
    .wgcna_title_ask = function(q, model) ""
  )

  out <- suppressWarnings(
    pgx.update_wgcna_summaries(pgx, list(llm_model = "x"))
  )

  expect_equal(names(out$ai$wgcna$extras), names(wgcna$me.genes))
  expect_equal(out$ai$wgcna$extras$MEblue$summary, "a module summary")
  expect_null(out$ai$wgcna$extras$MEblue$title)
})

test_that(".wgcna_title_ask returns an empty title rather than propagating a backend error", {
  testthat::local_mocked_bindings(
    requireNamespace = function(package, ...) FALSE,
    .package = "base"
  )
  expect_equal(.wgcna_title_ask("q", "x"), "")
})
