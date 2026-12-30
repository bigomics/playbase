# Synthetic count/expression fixture for the normal (no design, pruned) path.
# The unused sample sits between the two groups, features include a zero-count
# feature, and X is deliberately not the edgeR cpm fallback.
make_ngs_fit_fixture <- function() {
  samples <- c("A1", "A2", "unused", "B1", "A3", "B2", "B3")
  counts <- rbind(
    g1 = c(10, 12, 999, 100, 11, 110, 90),
    g2 = c(120, 130, 888, 15, 125, 12, 14),
    g3_zero = c(0, 0, 500, 0, 0, 0, 0),
    g4_low = c(1, 2, 777, 5, 1, 6, 4),
    g5 = c(5, 7, 0, 8, 6, 9, 7),
    g6 = c(30, 28, 1000, 4, 31, 3, 5),
    g7 = c(50, 55, 600, 80, 52, 85, 78)
  )
  colnames(counts) <- samples
  X <- rbind(
    g1 = c(2.0, 2.2, 9.0, 7.0, 2.1, 7.3, 6.8),
    g2 = c(8.0, 8.3, 9.0, 2.0, 8.2, 2.1, 2.3),
    g3_zero = c(1.0, 1.2, 9.0, 2.5, 1.1, 2.8, 2.6),
    g4_low = c(0.5, 0.7, 9.0, 1.5, 0.6, 1.8, 1.4),
    g5 = c(3.0, 3.2, 9.0, 4.0, 3.1, 4.3, 3.9),
    g6 = c(6.0, 6.2, 9.0, 1.0, 6.1, 0.8, 1.2),
    g7 = c(5.0, 5.4, 9.0, 6.2, 5.2, 6.4, 6.1)
  )
  colnames(X) <- samples
  contr <- cbind(B_vs_A = c(
    A1 = -1, A2 = -1, unused = 0, B1 = 1, A3 = -1, B2 = 1, B3 = 1
  ))
  rownames(contr) <- samples
  expected <- rowMeans(X[, c("B1", "B2", "B3"), drop = FALSE]) -
    rowMeans(X[, c("A1", "A2", "A3"), drop = FALSE])
  list(
    counts = counts,
    X = X,
    contr = contr,
    samples = data.frame(row.names = samples),
    expected = expected
  )
}

test_that("all gene-level methods return the group difference in X as logFC", {
  fx <- make_ngs_fit_fixture()
  methods <- c(
    "ttest", "ttest.welch", "wilcoxon.ranksum",
    "voom.limma", "trend.limma", "notrend.limma",
    "deseq2.wald", "deseq2.lrt", "edger.qlf", "edger.lrt"
  )
  res <- suppressMessages(suppressWarnings(
    playbase::ngs.fitContrastsWithAllMethods(
      counts = fx$counts,
      X = fx$X,
      samples = fx$samples,
      contr.matrix = fx$contr,
      methods = methods,
      prune.samples = TRUE,
      conform.output = TRUE
    )
  ))

  for (method in methods) {
    tbl <- res$outputs[[method]]$tables[[1]]
    expect_true("g3_zero" %in% rownames(tbl), info = method)
    expect_equal(
      unname(tbl[names(fx$expected), "logFC"]),
      unname(fx$expected),
      tolerance = 1e-6,
      info = method
    )
  }
})

test_that("edgeR and DESeq2 logFC recalculation leaves P-values unchanged", {
  fx <- make_ngs_fit_fixture()

  run_edger <- function(X) {
    suppressMessages(suppressWarnings(
      playbase::ngs.fitContrastsWithEDGER(
        counts = fx$counts,
        group = NULL,
        contr.matrix = fx$contr,
        design = NULL,
        X = X,
        method = "qlf",
        prune.samples = TRUE,
        conform.output = TRUE
      )
    ))
  }
  edger_x <- run_edger(fx$X)
  edger_none <- run_edger(NULL)
  expect_equal(edger_x$tables[[1]]$P.Value, edger_none$tables[[1]]$P.Value)
  expect_equal(edger_x$tables[[1]]$adj.P.Val, edger_none$tables[[1]]$adj.P.Val)
  expect_equal(
    unname(edger_x$tables[[1]][names(fx$expected), "logFC"]),
    unname(fx$expected),
    tolerance = 1e-6
  )

  run_deseq2 <- function(X) {
    suppressMessages(suppressWarnings(
      playbase::ngs.fitContrastsWithDESEQ2(
        counts = fx$counts,
        group = NULL,
        contr.matrix = fx$contr,
        design = NULL,
        X = X,
        test = "Wald",
        prune.samples = TRUE,
        conform.output = TRUE
      )
    ))
  }
  deseq2_x <- run_deseq2(fx$X)
  deseq2_none <- run_deseq2(NULL)
  expect_equal(deseq2_x$tables[[1]]$P.Value, deseq2_none$tables[[1]]$P.Value)
  expect_equal(deseq2_x$tables[[1]]$adj.P.Val, deseq2_none$tables[[1]]$adj.P.Val)
  expect_equal(
    unname(deseq2_x$tables[[1]][names(fx$expected), "logFC"]),
    unname(fx$expected),
    tolerance = 1e-6
  )
})

test_that("voom limma logFC matches X without changing statistics", {
  fx <- make_ngs_fit_fixture()
  tbl <- suppressMessages(playbase::ngs.fitContrastsWithLIMMA(
    fx$X, fx$contr,
    method = "voom",
    prune.samples = TRUE,
    conform.output = TRUE,
    timeseries = NULL
  ))$tables[[1]]

  expect_equal(
    unname(tbl[names(fx$expected), "logFC"]),
    unname(fx$expected),
    tolerance = 1e-6
  )

  kk <- which(fx$contr[, 1] != 0)
  X1 <- fx$X[, kk, drop = FALSE]
  y <- factor(c("neg", "o", "pos")[2 + sign(fx$contr[kk, 1])])
  design1 <- stats::model.matrix(~ 0 + y)
  v <- limma::voom(2**X1, design1, plot = FALSE)
  vfit <- suppressMessages(limma::lmFit(v, design1))
  contr1 <- matrix(c(-1, 0, 1), nrow = 3)
  rownames(contr1) <- c("yneg", "yo", "ypos")
  vfit <- suppressMessages(limma::contrasts.fit(
    vfit,
    contrasts = contr1[colnames(vfit), , drop = FALSE]
  ))
  efit <- limma::eBayes(vfit, trend = FALSE, robust = TRUE)
  expected_tbl <- limma::topTable(efit, coef = 1, sort.by = "none", number = Inf)
  expected_tbl <- expected_tbl[rownames(tbl), , drop = FALSE]

  expect_equal(tbl$P.Value, expected_tbl$P.Value)
  expect_equal(tbl$adj.P.Val, expected_tbl$adj.P.Val)
})
