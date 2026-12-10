##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

## The "fgsea" gene-set method keeps its name, result slot and result
## columns now that it runs on the hpGSEA engine (see
## test-gset-hpgsea-engine.R for the wrapper itself).

test_that('the "fgsea" gene-set method keeps its name, slot and columns', {
  skip_if_not_installed("hpgsea")
  set.seed(123)
  genes <- paste0("G", 1:120)
  X <- matrix(stats::rnorm(120 * 6), nrow = 120,
    dimnames = list(genes, paste0("S", 1:6)))
  X[1:25, 4:6] <- X[1:25, 4:6] + 1.5
  grp <- factor(c("A", "A", "A", "B", "B", "B"))
  design <- stats::model.matrix(~ 0 + grp)
  rownames(design) <- colnames(X)
  colnames(design) <- levels(grp)
  contr <- matrix(c(-1, 1), nrow = 2, dimnames = list(levels(grp), "B_vs_A"))
  G <- matrix(0L, nrow = 120, ncol = 3,
    dimnames = list(genes, c("UP", "DOWN", "MIXED")))
  G[1:30, "UP"] <- 1L
  G[91:120, "DOWN"] <- 1L
  G[c(5:15, 100:110), "MIXED"] <- 1L
  G <- Matrix::Matrix(G, sparse = TRUE)

  res <- playbase::gset.fitContrastsWithAllMethods(
    gmt = playbase::mat2gmt(G), X = X, G = G, design = design,
    contr.matrix = contr, methods = "fgsea", use.replaid = FALSE, mc.cores = 1
  )
  expect_named(res$meta, "B_vs_A")
  expect_named(res$sig.counts, "fgsea")
  out <- res$outputs$fgsea$B_vs_A
  expect_type(out[["LEADING GENES"]], "list")
  expect_equal(colnames(out), c("score", "p.value", "q.value", "SIZE", "LEADING GENES"))
  expect_identical(rownames(out), colnames(G))
  expect_true(all(vapply(out[["LEADING GENES"]], is.character, logical(1))))
  score_up <- out$score[rownames(out) == "UP" & out$SIZE > 0]
  expect_length(score_up, 1L)
  expect_true(is.finite(score_up) && score_up > 0)
})
