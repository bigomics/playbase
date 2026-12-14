#' Playbase#538: the fisher hit-list floor scales with the panel size.
#'
#' The floor pads a weak contrast's hit lists so fisher has something to test.
#' A fixed 100 is a sensible top-hits list on 20k RNA-seq genes, but it is most
#' of a 92-protein Olink panel, where nearly every set then overlaps the hits.
#' The floor is now min(100, ceiling(0.05 * n.features)).
nullPanel <- function(nfeat) {
  set.seed(538)
  X <- matrix(rnorm(nfeat * 8), nfeat, 8,
    dimnames = list(paste0("m", seq_len(nfeat)), paste0("s", 1:8))
  )
  gmt <- list(all = rownames(X))
  list(
    X = X,
    gmt = gmt,
    G = playbase::gmt2mat(gmt, bg = rownames(X)),
    contr = matrix(rep(c(-1, 1), each = 4),
      ncol = 1,
      dimnames = list(colnames(X), "B_vs_A")
    )
  )
}

fitFisher <- function(p, ...) {
  res <- playbase::gset.fitContrastsWithAllMethods(
    p$gmt, p$X, p$G,
    design = NULL, contr.matrix = p$contr, methods = "fisher", ...
  )
  out <- res$meta[["B_vs_A"]]
  rownames(out$p) <- rownames(out) ## dropped to save memory
  out
}

test_that("padding alone no longer enriches a null panel", {
  out <- fitFisher(nullPanel(60))
  ## with a fixed floor of 100 every one of the 60 features was a hit both
  ## ways, so a set holding the whole panel overlapped 60/60 and looked
  ## strongly enriched on a contrast with no signal at all
  expect_gt(out["all", "p"], 0.05)
})

test_that("the fisher hit floor is 5% of the panel, capped at 100", {
  hits <- function(nfeat) {
    p <- nullPanel(nfeat)
    seen <- NULL
    testthat::local_mocked_bindings(
      gset.fisher2 = function(genes.up, genes.dn, ...) {
        seen <<- c(up = length(genes.up), dn = length(genes.dn))
        data.frame(
          sign = 0, p.value = 1, q.value = 1, odd.ratio = NA, overlap = 0,
          row.names = names(p$gmt)
        )
      }
    )
    fitFisher(p)
    seen
  }

  expect_equal(hits(60), c(up = 3, dn = 3)) ## ceiling(0.05 * 60)
  expect_equal(hits(2000), c(up = 100, dn = 100)) ## unchanged from 2000 up
})
