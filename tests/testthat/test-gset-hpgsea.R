#' Tests for hp.gsea, the fast pre-ranked GSEA engine used by the
#' "hpgsea" gene set method.

skip_if_not(
  requireNamespace("hpgsea", quietly = TRUE),
  "the hpgsea package is not installed"
)

set.seed(4711)
ngenes <- 500L
genes <- paste0("G", seq_len(ngenes))
stats <- rnorm(ngenes)
names(stats) <- genes

## plant a strong up- and a strong down-regulated set
stats[genes[1:25]] <- 5
stats[genes[251:275]] <- -5

pathways <- list(
  up = genes[1:25],
  down = genes[251:275],
  rnd1 = sample(genes, 40),
  rnd2 = sample(genes, 20)
)

res <- playbase::hp.gsea(pathways, stats, nperm = 1000)

test_that("hp.gsea returns a data.frame with the expected columns", {
  expect_s3_class(res, "data.frame")
  expect_equal(
    colnames(res),
    c("pathway", "size", "ES", "NES", "pval", "padj")
  )
})

test_that("hp.gsea reports every tested gene set", {
  expect_setequal(res$pathway, names(pathways))
  expect_equal(nrow(res), length(pathways))
})

test_that("hp.gsea reports the correct set sizes", {
  expect_equal(res$size[res$pathway == "up"], 25L)
  expect_equal(res$size[res$pathway == "down"], 25L)
})

test_that("hp.gsea detects a planted signal", {
  expect_lt(res$pval[res$pathway == "up"], 0.05)
  expect_lt(res$pval[res$pathway == "down"], 0.05)
  ## the planted sets carry the strongest enrichment
  expect_true(all(abs(res$NES[res$pathway %in% c("up", "down")]) >=
                    max(abs(res$NES[!res$pathway %in% c("up", "down")]))))
  ## sign follows the direction of the planted genes
  expect_gt(res$NES[res$pathway == "up"], 0)
  expect_lt(res$NES[res$pathway == "down"], 0)
})

test_that("hp.gsea supports one-sided tests", {
  res.less <- playbase::hp.gsea(pathways, stats, nperm = 1000,
                                alternative = "less")
  expect_lt(res.less$pval[res.less$pathway == "down"], 0.05)
  expect_equal(res.less$pval[res.less$pathway == "up"], 1)
})

test_that("hp.gsea accepts a gene set matrix as well as a list", {
  mat <- Matrix::Matrix(0, nrow = ngenes, ncol = 4, sparse = TRUE)
  rownames(mat) <- genes
  colnames(mat) <- names(pathways)
  for (i in seq_along(pathways)) mat[pathways[[i]], i] <- 1

  res.mat <- playbase::hp.gsea(mat, stats, nperm = 1000)
  expect_setequal(res.mat$pathway, names(pathways))
  expect_equal(res.mat$size, res$size[match(res.mat$pathway, res$pathway)])
})

test_that("hp.gsea drops genes with missing statistics", {
  stats.na <- stats
  stats.na[genes[1:5]] <- NA
  res.na <- playbase::hp.gsea(pathways, stats.na, nperm = 1000)
  expect_equal(res.na$size[res.na$pathway == "up"], 20L)
})

test_that("hp.gsea errors on empty input", {
  expect_error(playbase::hp.gsea(list(), stats, nperm = 100))
  expect_error(playbase::hp.gsea(pathways, numeric(0), nperm = 100))
})

test_that("gset.fitContrastsWithAllMethods dispatches hpgsea", {
  ## small synthetic contrast: 200 genes, 6 vs 6 samples, one planted
  ## up-set. Checks that "hpgsea" is accepted as a method and that the
  ## output has the expected shape.
  set.seed(7)
  genes <- paste0("G", 1:200)
  samples <- paste0("S", 1:12)
  grp <- rep(c("ctrl", "trt"), each = 6)
  X <- matrix(rnorm(200 * 12), 200, 12, dimnames = list(genes, samples))
  X[genes[1:25], grp == "trt"] <- X[genes[1:25], grp == "trt"] + 2

  sets <- list(up = genes[1:25], rnd1 = sample(genes, 40), rnd2 = sample(genes, 20))
  G <- Matrix::Matrix(0, 200, 3, sparse = TRUE)
  rownames(G) <- genes
  colnames(G) <- names(sets)
  for (i in seq_along(sets)) G[sets[[i]], i] <- 1

  contr <- matrix(
    as.numeric(grp == "trt") / 6 - as.numeric(grp == "ctrl") / 6,
    12, 1, dimnames = list(samples, "grp")
  )

  res <- playbase::gset.fitContrastsWithAllMethods(
    gmt = playbase::mat2gmt(G), X = X, G = G,
    design = NULL, contr.matrix = contr,
    methods = c("hpgsea")
  )

  expect_true("hpgsea" %in% names(res$outputs))
  hp <- res$outputs[["hpgsea"]]$grp
  expect_equal(colnames(hp), c("score", "p.value", "q.value", "SIZE"))
  expect_equal(rownames(hp), names(sets))
  expect_equal(unname(hp$SIZE), c(25L, 40L, 20L))
  ## hpgsea reports no leading edge
  expect_false("LEADING GENES" %in% colnames(hp))
  ## the planted set is the top-ranked one
  expect_equal(rownames(hp)[which.max(hp$score)], "up")
  expect_true(hp["up", "p.value"] < 0.05)
  ## hpgsea is registered in the timing table
  expect_true("hpgsea" %in% rownames(res$timings))
})

test_that("\"fgsea\" is accepted as an alias for \"hpgsea\"", {
  ## "fgsea" was replaced by "hpgsea". Passing the old name must not
  ## silently drop the method: it has to resolve to hpgsea.
  set.seed(7)
  genes <- paste0("G", 1:200)
  samples <- paste0("S", 1:12)
  grp <- rep(c("ctrl", "trt"), each = 6)
  X <- matrix(rnorm(200 * 12), 200, 12, dimnames = list(genes, samples))
  X[genes[1:25], grp == "trt"] <- X[genes[1:25], grp == "trt"] + 2

  sets <- list(up = genes[1:25], rnd1 = sample(genes, 40))
  G <- Matrix::Matrix(0, 200, 2, sparse = TRUE)
  rownames(G) <- genes
  colnames(G) <- names(sets)
  for (i in seq_along(sets)) G[sets[[i]], i] <- 1

  contr <- matrix(
    as.numeric(grp == "trt") / 6 - as.numeric(grp == "ctrl") / 6,
    12, 1, dimnames = list(samples, "grp")
  )

  expect_message(
    res <- playbase::gset.fitContrastsWithAllMethods(
      gmt = playbase::mat2gmt(G), X = X, G = G,
      design = NULL, contr.matrix = contr,
      methods = c("fgsea")
    ),
    regexp = "replaced by"
  )
  ## only the hpgsea result is produced, under the hpgsea name
  expect_setequal(names(res$outputs), "hpgsea")
  expect_setequal(rownames(res$timings), "hpgsea")
  expect_equal(colnames(res$outputs[["hpgsea"]]$grp), c("score", "p.value", "q.value", "SIZE"))
})