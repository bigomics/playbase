##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

## Issue #574: the "fgsea" gene-set method is computed with the hpgsea
## engine through the internal adapter playbase:::pgx.gseaEnrichment(),
## which must keep the fgsea result interface (columns, sign of NES, one
## row per gene set).

hpgsea_fixture <- function() {
  set.seed(123)
  genes <- paste0("G", 1:600)
  stats <- rnorm(600)
  names(stats) <- genes
  stats[1:40] <- stats[1:40] + 2 ## shifted up
  stats[561:600] <- stats[561:600] - 2 ## shifted down
  list(
    stats = stats,
    gene_sets = list(
      SET_UP = genes[1:40],
      SET_DN = genes[561:600],
      SET_NULL = genes[201:250]
    )
  )
}

test_that("pgx.gseaEnrichment returns the fgsea result columns", {
  skip_if_not_installed("hpgsea")
  fx <- hpgsea_fixture()

  res <- playbase:::pgx.gseaEnrichment(fx$gene_sets, fx$stats, nperm = 1000)

  expect_s3_class(res, "data.frame")
  expect_named(
    res,
    c("pathway", "pval", "padj", "ES", "NES", "size", "leadingEdge", "stat")
  )
  expect_equal(nrow(res), length(fx$gene_sets))
  expect_setequal(res$pathway, names(fx$gene_sets))
  expect_type(res$size, "integer")
  expect_true(all(res$size == vapply(fx$gene_sets, length, integer(1))))
  expect_true(all(res$pval >= 0 & res$pval <= 1))
  expect_true(all(res$padj >= res$pval - 1e-12))
  ## leading edge genes are not produced by hpgsea: the column is kept empty
  expect_type(res$leadingEdge, "list")
  expect_true(all(vapply(res$leadingEdge, length, integer(1)) == 0))
})

test_that("pgx.gseaEnrichment keeps the sign and meaning of NES", {
  skip_if_not_installed("hpgsea")
  fx <- hpgsea_fixture()

  res <- playbase:::pgx.gseaEnrichment(fx$gene_sets, fx$stats, nperm = 1000)
  nes <- stats::setNames(res$NES, res$pathway)

  ## an up-shifted set ranks to the top (NES > 0), a down-shifted set to the
  ## bottom (NES < 0)
  expect_gt(nes[["SET_UP"]], 0)
  expect_lt(nes[["SET_DN"]], 0)
  expect_gt(nes[["SET_UP"]], nes[["SET_NULL"]])
  ## results are ordered by p-value
  expect_false(is.unsorted(res$pval))
})

test_that("pgx.gseaEnrichment keeps one row per gene set", {
  skip_if_not_installed("hpgsea")
  fx <- hpgsea_fixture()
  fx$gene_sets$SET_ABSENT <- c("NOT_A_GENE_1", "NOT_A_GENE_2")
  fx$gene_sets$SET_SINGLE <- names(fx$stats)[1]

  res <- playbase:::pgx.gseaEnrichment(fx$gene_sets, fx$stats, nperm = 1000)

  ## untestable sets are dropped (as fgsea drops minSize sets)
  expect_setequal(res$pathway, c("SET_UP", "SET_DN", "SET_NULL"))
  expect_false(any(c("SET_ABSENT", "SET_SINGLE") %in% res$pathway))

  ## the same input keeps the same rows (the permutation is random, so the
  ## p-value order may differ between runs)
  res2 <- playbase:::pgx.gseaEnrichment(fx$gene_sets, fx$stats, nperm = 1000)
  expect_equal(names(res), names(res2))
  expect_setequal(res$pathway, res2$pathway)

  ## the engine does not consume (or leak) the caller's RNG stream, and
  ## leaves no seed behind when the caller had none
  set.seed(7)
  rng_before <- stats::runif(1)
  set.seed(7)
  invisible(playbase:::pgx.gseaEnrichment(fx$gene_sets, fx$stats, nperm = 100))
  expect_equal(stats::runif(1), rng_before)

  rm(".Random.seed", envir = globalenv())
  invisible(playbase:::pgx.gseaEnrichment(fx$gene_sets, fx$stats, nperm = 100))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("pgx.gseaEnrichment handles duplicated and missing ranks", {
  skip_if_not_installed("hpgsea")
  fx <- hpgsea_fixture()
  stats <- fx$stats
  names(stats)[1:3] <- names(stats)[1] ## duplicated gene names
  stats[10] <- NA

  expect_no_error(
    res <- playbase:::pgx.gseaEnrichment(fx$gene_sets[1:2], stats, nperm = 100)
  )
  expect_setequal(res$pathway, c("SET_UP", "SET_DN"))

  ## too few ranked genes: nothing can be scored, no error, empty result
  expect_no_error(
    res2 <- playbase:::pgx.gseaEnrichment(fx$gene_sets[1:2], fx$stats[1:5], nperm = 100)
  )
  expect_equal(nrow(res2), 0L)
  expect_equal(names(res2), names(res))

  ## min_size = 1 is raised to 2 without a warning when no ranked set has
  ## a single gene (nothing is dropped)
  expect_no_warning(
    playbase:::pgx.gseaEnrichment(fx$gene_sets, fx$stats, nperm = 100, min_size = 1)
  )

  ## unnamed ranks: nothing can be scored, and no engine failure is claimed
  expect_no_warning(
    res3 <- playbase:::pgx.gseaEnrichment(fx$gene_sets, unname(fx$stats), nperm = 100)
  )
  expect_equal(nrow(res3), 0L)

  ## nperm = 0 is the engine's ES-only mode: ES is computed, pval/NES are NA
  expect_no_warning(
    res4 <- playbase:::pgx.gseaEnrichment(fx$gene_sets, fx$stats, nperm = 0)
  )
  expect_setequal(res4$pathway, names(fx$gene_sets))
  expect_false(any(is.na(res4$ES)))
  expect_true(all(is.na(res4$pval) & is.na(res4$padj) & is.na(res4$NES)))

  ## empty input
  expect_equal(nrow(playbase:::pgx.gseaEnrichment(list(), fx$stats)), 0L)
  expect_equal(nrow(playbase:::pgx.gseaEnrichment(fx$gene_sets, NULL)), 0L)
})

test_that("an engine failure is surfaced instead of looking like nothing enriched", {
  skip_if_not_installed("hpgsea")
  fx <- hpgsea_fixture()
  ns <- asNamespace("playbase")
  ## the engine call the adapter makes (the installed package exports it;
  ## the loaded one does not, so the adapter's own call applies there)
  run <- if (exists(".hpgsea.run", envir = ns, inherits = FALSE)) ns[[".hpgsea.run"]] else NULL
  skip_if(is.null(run), "engine binding is not exported by this build")

  ## the failed call warns, and returns the empty result ...
  local({
    on.exit({
      unlockBinding(".hpgsea.run", ns)
      assign(".hpgsea.run", run, envir = ns)
      lockBinding(".hpgsea.run", ns)
    })
    unlockBinding(".hpgsea.run", ns)
    assign(".hpgsea.run", function(...) stop("engine unavailable"), envir = ns)
    fail <- tryCatch(
      playbase:::pgx.gseaEnrichment(fx$gene_sets, fx$stats, nperm = 100),
      warning = function(w) w
    )
    expect_s3_class(fail, "warning")
    expect_match(conditionMessage(fail), "hpGSEA engine failed")
    res <- suppressWarnings(playbase:::pgx.gseaEnrichment(fx$gene_sets, fx$stats, nperm = 100))
    expect_equal(nrow(res), 0L)
    expect_named(res, c("pathway", "pval", "padj", "ES", "NES", "size", "leadingEdge", "stat"))
  })

  ## ... whereas nothing enriched returns the empty result without a warning:
  ## the condition, not the table, tells the two apart
  expect_no_warning(
    empty <- playbase:::pgx.gseaEnrichment(fx$gene_sets, fx$stats[1:5], nperm = 100)
  )
  expect_equal(nrow(empty), 0L)
  expect_no_warning(
    scored <- playbase:::pgx.gseaEnrichment(fx$gene_sets, fx$stats, nperm = 100)
  )
  expect_gt(nrow(scored), 0L)
})

test_that("the caller-visible drug MOA enrichment fails loudly and keeps singleton tokens", {
  skip_if_not_installed("hpgsea")
  set.seed(7)
  drugs <- paste0("drug", 1:30)
  dsea <- data.frame(
    NES = rnorm(30),
    moa = c(rep("A", 8), rep("B", 7), rep("C", 6), paste0("solo", 1:9)),
    target = c(rep("T1", 10), rep("T2", 10), paste0("t", 1:10)),
    row.names = drugs,
    stringsAsFactors = FALSE
  )

  res <- suppressWarnings(playbase:::drugs.moaEnrichment(dsea, field = "moa", nperm = 200))
  ## the tokens shared by one drug only stay in the table (fgsea scored
  ## them), with an NA NES the engine cannot compute
  expect_setequal(res$pathway, unique(dsea$moa))
  solo <- res[grepl("^solo", res$pathway), ]
  expect_equal(nrow(solo), 9L)
  expect_true(all(is.na(solo$NES) & is.na(solo$pval)))
  expect_true(all(solo$size == 1L))
  ## the shared tokens are scored
  expect_false(any(is.na(res$NES[res$pathway %in% c("A", "B", "C")])))

  ## an engine failure raises (with the engine's warning) instead of coming
  ## back as an all-NA table; an unrelated engine warning still passes
  ## through. The call the adapter makes is replaced in the package
  ## namespace, unlocked for the call and restored after it (where the
  ## loaded package does not export it, that call applies and this part is
  ## skipped; the installed-package run covers it)
  ns <- asNamespace("playbase")
  engine <- get0(".hpgsea.run", envir = ns, inherits = FALSE)
  if (!is.null(engine)) {
    moa.with.engine <- function(fn) {
      tryCatch(
        local({
          on.exit({
            unlockBinding(".hpgsea.run", ns)
            assign(".hpgsea.run", engine, envir = ns)
            lockBinding(".hpgsea.run", ns)
          })
          unlockBinding(".hpgsea.run", ns)
          assign(".hpgsea.run", fn, envir = ns)
          playbase:::drugs.moaEnrichment(dsea, field = "moa", nperm = 200)
        }),
        error = function(e) e,
        warning = function(w) w
      )
    }
    fail.moa <- moa.with.engine(function(...) {
      warning("[pgx.gseaEnrichment] hpGSEA engine failed, returning an empty result: unavailable")
      data.frame(set = character(0), ES = numeric(0))
    })
    expect_match(conditionMessage(fail.moa), "hpGSEA engine failed")
    ## a result without a failure yields the table: the missing singleton
    ## tokens are kept as NA rows, nothing raises
    ok.moa <- moa.with.engine(function(stats, gene_sets, ...) {
      data.frame(
        ## the adapter passes make.unique() names: keep the token itself
        set = unique(dsea$moa)[match(names(gene_sets), make.unique(unique(dsea$moa)))],
        ES = rep(1, length(gene_sets)),
        NES = rep(1.5, length(gene_sets)),
        p_value = rep(0.01, length(gene_sets)),
        adj_p_value = rep(0.02, length(gene_sets))
      )
    })
    expect_s3_class(ok.moa, "data.frame")
    expect_setequal(ok.moa$pathway, unique(dsea$moa))
  }
  ## empty input: nothing enriched, NULL without an error
  expect_null(playbase:::drugs.moaEnrichment(dsea[0, ], nperm = 200))
})

test_that("the fgsea method of gset.fitContrastsWithAllMethods uses the adapter", {
  skip_if_not_installed("hpgsea")
  set.seed(42)
  genes <- paste0("G", 1:200)
  X <- matrix(
    rnorm(200 * 6), nrow = 200, ncol = 6,
    dimnames = list(genes, paste0("S", 1:6))
  )
  X[1:30, 3:6] <- X[1:30, 3:6] + 2
  X[101:140, 5:6] <- X[101:140, 5:6] - 1.5
  gmt <- list(SET_A = genes[1:40], SET_C = genes[101:160], SET_D = genes[165:199])
  G <- playbase::gmt2mat(gmt, bg = genes, sparse = TRUE)
  grp <- factor(c("A", "A", "B", "B", "C", "C"))
  design <- model.matrix(~ 0 + grp)
  rownames(design) <- colnames(X)
  colnames(design) <- levels(grp)
  contr.matrix <- matrix(
    c(-1, 1, 0, -1, 0, 1), nrow = 3, ncol = 2,
    dimnames = list(levels(grp), c("B_vs_A", "C_vs_A"))
  )

  ## min_size = 1 is raised to 2 by the engine: expected and checked below
  res <- suppressWarnings(suppressMessages(gset.fitContrastsWithAllMethods(
    gmt = gmt, X = X, G = G, design = design, contr.matrix = contr.matrix,
    methods = "fgsea", mc.cores = 1
  )))

  expect_named(res$outputs, "fgsea")
  expect_true(all(c("B_vs_A", "C_vs_A") %in% names(res$outputs$fgsea)))
  out <- res$outputs$fgsea$B_vs_A
  expect_named(out, c("score", "p.value", "q.value", "SIZE", "LEADING GENES"))
  expect_equal(rownames(out), names(gmt))
  expect_equal(unname(out$SIZE), c(40, 60, 35))
  expect_false(any(is.na(out$score)))
  ## SET_A is up in B and SET_C down: the sign of the score follows
  expect_gt(out["SET_A", "score"], 0)
  expect_lt(out["SET_C", "score"], 0)
  expect_named(res$sig.counts, "fgsea")

  ## ... and every other method keeps running next to it
  res2 <- suppressWarnings(suppressMessages(gset.fitContrastsWithAllMethods(
    gmt = gmt, X = X, G = G, design = design, contr.matrix = contr.matrix,
    methods = c("fisher", "camera", "fgsea"), mc.cores = 1
  )))
  expect_setequal(names(res2$sig.counts), c("fisher", "camera", "fgsea"))
  expect_equal(rownames(res2$outputs$fgsea$B_vs_A), names(gmt))

  ## a single-gene set asks min_size = 1: the engine cannot score it, so
  ## the caller is warned, and the set keeps its row as all-NA (fgsea gave
  ## an NA row too) with a blank, not "NA", LEADING GENES
  gmt2 <- c(gmt, list(SET_SINGLE = genes[1]))
  G2 <- playbase::gmt2mat(gmt2, bg = genes, sparse = TRUE)
  res3 <- NULL
  expect_warning(
    res3 <- suppressMessages(gset.fitContrastsWithAllMethods(
      gmt = gmt2, X = X, G = G2, design = design, contr.matrix = contr.matrix,
      methods = "fgsea", mc.cores = 1
    )),
    "SET_SINGLE"
  )
  out3 <- res3$outputs$fgsea$B_vs_A
  expect_equal(rownames(out3), names(gmt2))
  expect_true(all(is.na(unlist(out3["SET_SINGLE", c("score", "p.value", "q.value", "SIZE")]))))
  expect_equal(unname(out3[, "LEADING GENES"]), rep("", nrow(out3)))
  expect_false(any(is.na(out3[, "LEADING GENES"])))
  expect_false(any(is.na(out3[rownames(gmt), "score"])))
})

test_that("mofa.compute_enrichment aligns a factor that cannot score every set", {
  skip_if_not_installed("hpgsea")
  set.seed(11)
  ## two datatypes of 100 genes each: a set can be testable in one factor
  ## and not in another (fewer than two ranked genes outside it)
  W <- matrix(0, nrow = 200, ncol = 2,
              dimnames = list(c(paste0("G", 1:100), paste0("transcript:", "T", 1:100)),
                              c("Factor1", "Factor2")))
  W[cbind(sample(200, 80), 1)] <- rnorm(80) * 2
  W[cbind(sample(200, 80), 2)] <- rnorm(80) * 2
  gmt <- list(
    SET_A = paste0("G", 1:30), SET_B = paste0("G", 31:60),
    SET_C = paste0("G", 61:100), SET_D = paste0("T", 1:40)
  )
  G <- playbase::gmt2mat(gmt, bg = c(paste0("G", 1:100), paste0("T", 1:100)), sparse = TRUE)
  rownames(G) <- rownames(W)

  res <- suppressWarnings(mofa.compute_enrichment(W, G, ntop = 4))
  expect_named(res, c("table", "NES", "pval", "padj"))
  expect_lte(nrow(res$NES), 4L)
  expect_equal(dim(res$NES), c(nrow(res$table[[1]]), 2L))
  expect_equal(dim(res$NES), dim(res$pval))
  expect_equal(dim(res$NES), dim(res$padj))
  expect_equal(colnames(res$NES), c("Factor1", "Factor2"))
  for (k in names(res$table)) {
    expect_equal(unname(res$table[[k]]$NES), unname(res$NES[, k]))
    expect_equal(rownames(res$table[[k]]), rownames(res$NES))
    expect_equal(length(res$table[[k]]$size), nrow(res$table[[k]]))
    expect_true(all(c("pathway", "NES", "pval", "padj", "size", "leadingEdge") %in% names(res$table[[k]])))
  }
  expect_false(any(is.na(res$NES)))
})

test_that("pgx.addEnrichmentSignaturesH5 keeps one GSEA row per gene set per contrast", {
  skip_if_not_installed("hpgsea")
  skip_if_not_installed("rhdf5")
  skip_if_not_installed("playdata")
  set.seed(3)
  genes <- intersect(colnames(playdata::GSETxGENE), paste0("G", 1:400))
  skip_if(length(genes) < 100, "not enough hallmark genes in this fixture")
  ## contrasts with different missing genes: the engine leaves out a
  ## different number of sets per contrast, which used to break cbind
  X <- matrix(rnorm(length(genes) * 3), nrow = length(genes),
              dimnames = list(genes, c("c1", "c2", "c3")))
  X[1:40, 1] <- NA
  X[1:80, 2] <- X[1:80, 2] + 0.05
  X[1:40, 3] <- X[1:40, 3] + 5
  f <- tempfile(fileext = ".h5")
  on.exit(unlink(f), add = TRUE)
  rhdf5::h5createFile(f)
  rhdf5::h5write(X, f, "data/matrix")
  rhdf5::h5write(rownames(X), f, "data/rownames")
  rhdf5::h5write(colnames(X), f, "data/colnames")

  expect_no_error(
    pgx.addEnrichmentSignaturesH5(f, X = X, methods = "gsea")
  )
  F1 <- rhdf5::h5read(f, "enrichment/GSEA")
  sets <- rhdf5::h5read(f, "enrichment/genesets")
  expect_equal(nrow(F1), length(sets))
  expect_equal(colnames(F1), colnames(X))
  expect_false(any(is.na(F1)))
})
