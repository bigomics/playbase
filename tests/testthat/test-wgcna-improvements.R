## Regression tests for the "wgcna improvements" PR:
## - wgcna.getTopMEfeatures lost gene names on colSds(), breaking sortby="sd"
## - moduleMembership columns are either ME-prefixed or bare colour names
## - wgcna.init(compute = FALSE) fills only cheap legacy settings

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

test_that("wgcna.getTopMEfeatures tolerates bare or ME-prefixed moduleMembership", {
  genes <- paste0("g", 1:4)
  colors <- c("blue", "blue", "blue", "blue")
  names(colors) <- genes
  datExpr <- matrix(1, nrow = 4, ncol = 4, dimnames = list(NULL, genes))
  mm <- matrix(c(0.1, 0.9, 0.3, 0.5), ncol = 1, dimnames = list(genes, "MEblue"))

  wgcna_me <- list(net = list(colors = colors), datExpr = datExpr,
                   stats = list(moduleMembership = mm))
  top_me <- wgcna.getTopMEfeatures(wgcna_me, n = 4, sortby = "mm")
  expect_equal(top_me[["MEblue"]], c("g2", "g4", "g3", "g1"))

  colnames(mm) <- "blue"
  wgcna_bare <- list(net = list(colors = colors), datExpr = datExpr,
                     stats = list(moduleMembership = mm))
  top_bare <- wgcna.getTopMEfeatures(wgcna_bare, n = 4, sortby = "mm")
  expect_equal(top_bare[["MEblue"]], c("g2", "g4", "g3", "g1"))
})

test_that("wgcna.init(compute = FALSE) fills only cheap legacy settings", {
  MEs <- matrix(rnorm(4 * 6), nrow = 6, ncol = 4,
                dimnames = list(paste0("s", 1:6), c("MEblue", "MEyellow", "MEgreen", "MEred")))
  wgcna <- list(
    datExpr = matrix(rnorm(6 * 4), nrow = 6, ncol = 4,
                     dimnames = list(paste0("s", 1:6), paste0("g", 1:4))),
    datTraits = data.frame(trait = rnorm(6), row.names = paste0("s", 1:6)),
    net = list(MEs = MEs, colors = rep(c("blue", "yellow", "green", "red"), each = 6))
  )

  out <- wgcna.init(wgcna, compute = FALSE)

  expect_equal(out$networktype, "unsigned")
  expect_equal(out$tomtype, "signed")
  expect_equal(out$power, 6)
  expect_null(out$svTOM)
  expect_null(out$modTraits)
  expect_null(out$stats)
  expect_null(out$graph)
})

test_that("wgcna.create_module_titles picks up the extras passed in, not a hardcoded slot", {
  testthat::local_mocked_bindings(
    .ai_report_run_prompt = function(bp, ai) {
      list(report = paste("title for:", bp$board), prompt = "", usage = NULL)
    }
  )

  extras <- list(MEblue = list(summary = "blue module summary"))
  desc <- wgcna.create_module_titles(list(), model = "x:y", extras = extras, from = "extras")

  expect_equal(names(desc), "MEblue")
  expect_true(grepl("blue module summary", desc[["MEblue"]]))
})
