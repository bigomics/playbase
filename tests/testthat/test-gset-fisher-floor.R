#' Issue #538: the fisher hit lists were always padded to 100 features per
#' direction, however many features the panel has. That is 0.5% of an RNA-seq
#' panel, but half of a 430-metabolite panel. Each list is padded to
#' min(100, 20% of the measured features) now: unchanged from 500 features up,
#' fewer below.

#' A small simulated panel with 40 strong up-regulated features. Separate
#' per-feature noise means limma finds no hits, so the fisher hit lists are
#' pure padding: the features with the most extreme logFC.
fisher_panel <- function(nfeat = 429, n = 8) {
  set.seed(11)
  genes <- sprintf("G%04d", seq_len(nfeat))
  X <- matrix(rnorm(nfeat * n), nfeat, n,
    dimnames = list(genes, sprintf("S%d", seq_len(n)))
  )
  set.seed(99)
  X <- X + matrix(rnorm(nfeat, sd = 0.3), nfeat, n)
  X[seq_len(40), 5:8] <- X[seq_len(40), 5:8] + 4
  gmt <- list(up = genes[c(1:28, 60)], other = genes[100:130])
  G <- playbase::gmt2mat(gmt, bg = genes)
  contr.matrix <- matrix(rep(c(-1, 1), each = 4), n, 1,
    dimnames = list(colnames(X), "B_vs_A")
  )
  list(X = X, gmt = gmt, G = G, contr.matrix = contr.matrix)
}

#' Record the length of the up and down hit lists as they are handed to
#' gset.fisher2. gset.fisher is replaced by a recorder that returns a one-row
#' result, so the two calls gset.fisher2 makes per contrast are the last two
#' records. With three hits up and none down, the padded lists hold
#' fisher.npad features each, and no more than the panel has.
fisher_hit_lists <- function(nfeat, n = 6L, ...) {
  lists <- integer(0)
  record <- function(genes, genesets, verbose = 1, ...) {
    lists <<- c(lists, length(genes))
    data.frame(
      p.value = 0.5, q.value = 0.5, odd.ratio = 1, N = 1, size = 1,
      overlap = "1/1", row.names = "a"
    )
  }
  testthat::local_mocked_bindings(gset.fisher = record, .package = "playbase")

  set.seed(1746)
  genes <- sprintf("G%04d", seq_len(nfeat))
  X <- matrix(rnorm(nfeat * n), nfeat, n,
    dimnames = list(genes, sprintf("S%d", seq_len(n)))
  )
  X[seq_len(3), 4:6] <- X[seq_len(3), 4:6] + 5 ## three hits up, none down
  gmt <- list(set1 = genes[seq_len(10)], set2 = genes[c(20, 30)])
  G <- playbase::gmt2mat(gmt, bg = genes)

  playbase::gset.fitContrastsWithAllMethods(
    gmt = gmt, X = X, G = G, design = NULL,
    contr.matrix = matrix(c(-1, 1), n, 1,
      dimnames = list(colnames(X), "B_vs_A")
    ),
    methods = "fisher", mc.cores = 1, ...
  )
  lists[length(lists) + c(-1, 0)]
}

test_that("fisher pads a small panel to 20% of it", {
  expect_equal(fisher_hit_lists(60), c(12, 12))
  expect_equal(fisher_hit_lists(92), c(19, 19)) ## Olink Target 96
  expect_equal(fisher_hit_lists(429), c(86, 86)) ## a 430-metabolite panel
  expect_equal(fisher_hit_lists(493), c(99, 99))
})

test_that("fisher keeps padding to 100 features from 500 features up", {
  expect_equal(fisher_hit_lists(500), c(100, 100))
  expect_equal(fisher_hit_lists(2000), c(100, 100))
  expect_equal(fisher_hit_lists(30000), c(100, 100))
})

test_that("fisher.npad overrides the scaled floor", {
  expect_equal(fisher_hit_lists(2000, fisher.npad = 40), c(40, 40))
  expect_equal(fisher_hit_lists(92, fisher.npad = 30), c(30, 30))
})

test_that("a panel under 20 features is padded to all of it", {
  ## 20% would round to one or two features, so every feature is a hit and the
  ## down list keeps the three features whose logFC is smallest
  expect_equal(fisher_hit_lists(5), c(5, 5))
  expect_equal(fisher_hit_lists(12), c(12, 12))
  expect_equal(fisher_hit_lists(20), c(4, 4))
})

test_that("a shorter list keeps a co-regulated set's hits in the test", {
  ## The 29 measured members of 'up' are up-regulated as a block, so they top
  ## the logFC order even without limma hits, and the padding is all most
  ## panels have. On a 60-feature list most of the set is a hit and fisher
  ## separates it from the background; padded to 100 the same set is buried
  ## among features that are not hits and can no longer be told apart.
  p <- fisher_panel()
  top <- rownames(p$X)[seq_len(100)]
  expect_gte(length(intersect(top[seq_len(60)], p$gmt$up)), 20)
  ft <- function(list) {
    playbase::gset.fisher(
      list, p$gmt,
      background = rownames(p$X), fdr = 1, nmin = 3, mc = FALSE,
      min.genes = 0, max.genes = 99999, verbose = 0
    )
  }
  shorter <- ft(top[seq_len(60)])
  longer <- ft(top)
  expect_lt(shorter["up", "p.value"], 1e-6)
  expect_lt(shorter["up", "p.value"], longer["up", "p.value"])
})

test_that("a contrast pads to the features it measured", {
  ## the floor is a share of the panel; a contrast whose limma fit has fewer
  ## features (here the NAs across two samples leave 408 measured) must not
  ## ask for more of them than it measured
  p <- fisher_panel(nfeat = 429)
  p$X[seq(10, 429, 10), 1] <- NA
  p$X[seq(20, 429, 20), 2] <- NA
  lists <- integer(0)
  record <- function(genes, genesets, verbose = 1, ...) {
    lists <<- c(lists, length(genes))
    data.frame(
      p.value = 0.5, q.value = 0.5, odd.ratio = 1, N = 1, size = 1,
      overlap = "1/1", row.names = "up"
    )
  }
  testthat::local_mocked_bindings(gset.fisher = record, .package = "playbase")
  suppressMessages(playbase::gset.fitContrastsWithAllMethods(
    gmt = p$gmt, X = p$X, G = p$G, design = NULL,
    contr.matrix = p$contr.matrix, methods = "fisher", mc.cores = 1
  ))
  ## the hit lists of this contrast hold at most what it measured (408)
  expect_true(all(lists <= 408L))
})
