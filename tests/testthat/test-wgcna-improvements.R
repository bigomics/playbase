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
    wgcna.plotModuleTrajectory.scatter = function(pos, xlab, ylab, cex, pch, col) {
      captured <<- pos
      graphics::plot.new()
      graphics::plot.window(range(pos[, 1]), range(pos[, 2]))
    },
    .package = "playbase"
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
  # An environment is a mutable reference, so the mock can append to it
  # without rebinding a local variable that would be lost afterwards.
  seen <- new.env()
  seen$log <- list()
  testthat::local_mocked_bindings(
    omicsai_config = function(...) list(...),
    omicsai_gen_text = function(board, config, ...) {
      seen$log <- append(seen$log, list(list(board = board, config = config)))
      list(text = "immune response title", metadata = list())
    },
    .package = "omicsai"
  )

  extras <- list(MEblue = list(summary = "blue module summary"))
  ai <- list(llm_model = "gpt-5", credentials = NULL, timeout_seconds = 30, retries = 1)
  desc <- suppressMessages(
    wgcna.create_module_titles(list(), ai, extras = extras, from = "extras")
  )

  expect_equal(names(desc), "MEblue")
  expect_equal(desc[["MEblue"]], "immune response title")
  # The stored summary must reach the prompt, and the model id must pass through.
  call1 <- seen$log[[1]]
  expect_true(grepl("blue module summary", call1$board, fixed = TRUE))
  expect_equal(call1$config$model, "gpt-5")
})

test_that("wgcna.create_module_titles skips a module when the LLM returns an empty title", {
  testthat::local_mocked_bindings(
    omicsai_config = function(...) list(...),
    omicsai_gen_text = function(board, config, ...) list(text = "", metadata = list()),
    .package = "omicsai"
  )

  extras <- list(MEblue = list(summary = "blue module summary", title = "old title"))
  desc <- suppressMessages(
    wgcna.create_module_titles(list(), list(llm_model = "gpt-5"),
                              extras = extras, from = "extras")
  )

  # An empty answer must not blank (or create) a title entry.
  expect_null(desc)
})

test_that("wgcna.create_module_titles is best-effort when the LLM call fails", {
  testthat::local_mocked_bindings(
    omicsai_config = function(...) list(...),
    omicsai_gen_text = function(board, config, ...) stop("provider timeout"),
    .package = "omicsai"
  )

  extras <- list(MEblue = list(summary = "blue module summary", title = "old title"))
  ai <- list(llm_model = "gpt-5")

  # Default: the failure is reported and the module skipped, without aborting.
  expect_null(suppressMessages(
    wgcna.create_module_titles(list(), ai, extras = extras, from = "extras")
  ))
  # warn: reported as a warning, result still NULL (stored title kept).
  expect_warning(
    suppressMessages(
      wgcna.create_module_titles(list(), c(ai, list(on_error = "warn")),
                                extras = extras, from = "extras")
    ),
    "title query failed"
  )
  # abort: the error propagates, as the caller asked for.
  expect_error(
    suppressMessages(
      wgcna.create_module_titles(list(), c(ai, list(on_error = "abort")),
                                extras = extras, from = "extras")
    ),
    "title query failed"
  )
})

test_that("one module's failed title query does not abort the other modules", {
  n <- 0L
  testthat::local_mocked_bindings(
    omicsai_config = function(...) list(...),
    omicsai_gen_text = function(board, config, ...) {
      n <<- n + 1L
      if (n == 1L) stop("provider timeout")
      list(text = "second title", metadata = list())
    },
    .package = "omicsai"
  )

  extras <- list(
    MEblue = list(summary = "blue module summary"),
    MEturquoise = list(summary = "turquoise module summary")
  )
  desc <- suppressMessages(
    wgcna.create_module_titles(list(), list(llm_model = "gpt-5"),
                              extras = extras, from = "extras")
  )

  expect_equal(names(desc), "MEturquoise")
})

test_that("wgcna.create_module_titles skips modules with no stored summary", {
  seen <- 0L
  testthat::local_mocked_bindings(
    omicsai_config = function(...) list(...),
    omicsai_gen_text = function(board, config, ...) {
      seen <<- seen + 1L
      list(text = "a title", metadata = list())
    },
    .package = "omicsai"
  )

  extras <- list(
    MEblue = list(summary = "blue module summary"),
    MEturquoise = list()  # no summary stored, e.g. failed summarisation
  )
  desc <- suppressMessages(
    wgcna.create_module_titles(list(), list(llm_model = "gpt-5"),
                              extras = extras, from = "extras")
  )

  expect_equal(names(desc), "MEblue")
  expect_equal(seen, 1L)  # the LLM is asked only for the module with a summary
})

test_that("wgcna.create_module_titles falls back to GSEA results when extras are absent", {
  seen <- new.env()
  seen$log <- list()
  testthat::local_mocked_bindings(
    omicsai_config = function(...) list(...),
    omicsai_gen_text = function(board, config, ...) {
      seen$log <- append(seen$log, list(board))
      list(text = "gsea title", metadata = list())
    },
    .package = "omicsai"
  )

  wgcna <- list(
    me.genes = list(MEblue = c("g1", "g2")),
    ## WGCNAplus returns per-module data frames with a `geneset` column
    ## (default numeric row names), as run_enrichment_methods builds them.
    gsea = list(MEblue = data.frame(
      geneset = c("regulatory region", "immune response"),
      score = c(2, 1),
      stringsAsFactors = FALSE
    ))
  )
  desc <- suppressMessages(
    wgcna.create_module_titles(wgcna, list(llm_model = "gpt-5"), from = "gsea")
  )

  expect_equal(desc[["MEblue"]], "gsea title")
  expect_true(grepl("regulatory region", seen$log[[1]], fixed = TRUE))
})

test_that("wgcna.create_module_titles orders GSEA gene sets by significance", {
  seen <- new.env()
  seen$log <- list()
  testthat::local_mocked_bindings(
    omicsai_config = function(...) list(...),
    omicsai_gen_text = function(board, config, ...) {
      seen$log <- append(seen$log, list(board))
      list(text = "gsea title", metadata = list())
    },
    .package = "omicsai"
  )

  ## Stored order is deliberately NOT by significance: q.value ascending would
  ## put "beta set" first, so the order the prompt lists proves the sort ran.
  wgcna <- list(
    me.genes = list(MEblue = c("g1", "g2")),
    gsea = list(MEblue = data.frame(
      geneset = c("alpha set", "beta set", "gamma set"),
      q.value = c(0.9, 0.1, 0.5),
      stringsAsFactors = FALSE
    ))
  )
  desc <- suppressMessages(
    wgcna.create_module_titles(wgcna, list(llm_model = "gpt-5"), from = "gsea")
  )

  expect_equal(desc[["MEblue"]], "gsea title")
  ## q.value ascending: beta (0.1), gamma (0.5), alpha (0.9).
  gs <- strsplit(sub(".*Input: ", "", seen$log[[1]]), "; ")[[1]]
  expect_equal(gs, c("beta set", "gamma set", "alpha set"))
})

test_that("wgcna.create_module_titles orders GSEA gene sets by score descending", {
  seen <- new.env()
  seen$log <- list()
  testthat::local_mocked_bindings(
    omicsai_config = function(...) list(...),
    omicsai_gen_text = function(board, config, ...) {
      seen$log <- append(seen$log, list(board))
      list(text = "gsea title", metadata = list())
    },
    .package = "omicsai"
  )

  ## Stored order is deliberately NOT by score: descending score would put
  ## "beta set" first, so the order the prompt lists proves the sort ran.
  wgcna <- list(
    me.genes = list(MEblue = c("g1", "g2")),
    gsea = list(MEblue = data.frame(
      geneset = c("alpha set", "beta set", "gamma set"),
      score = c(1, 3, 2),
      stringsAsFactors = FALSE
    ))
  )
  desc <- suppressMessages(
    wgcna.create_module_titles(wgcna, list(llm_model = "gpt-5"), from = "gsea")
  )

  expect_equal(desc[["MEblue"]], "gsea title")
  ## score descending: beta (3), gamma (2), alpha (1).
  gs <- strsplit(sub(".*Input: ", "", seen$log[[1]]), "; ")[[1]]
  expect_equal(gs, c("beta set", "gamma set", "alpha set"))
})
