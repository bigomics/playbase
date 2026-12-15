## Playbase integration with the direct preprocessing leaf.
##
## These tests cover metadata reduction and the explicit final alignment.
## Numerical family behavior is tested in playbase.preprocess itself.

make_preprocess_fixture <- function() {
  counts <- matrix(
    c(
      10,
      11,
      30,
      31,
      0,
      0,
      8,
      9,
      5,
      6,
      7,
      8
    ),
    nrow = 3L,
    byrow = TRUE,
    dimnames = list(c("a", "b", "c"), paste0("s", 1:4))
  )
  samples <- data.frame(
    group = c("control", "control", "case", "case"),
    batch = c("one", "two", "one", "two"),
    row.names = colnames(counts)
  )
  contrasts <- matrix(
    samples$group,
    ncol = 1L,
    dimnames = list(colnames(counts), "case_vs_control")
  )
  list(counts = counts, samples = samples, contrasts = contrasts)
}

test_that("leaf reduces the contrast design without changing source counts", {
  fixture <- make_preprocess_fixture()
  result <- playbase.preprocess::pgx.preprocess(
    counts = fixture$counts,
    samples = fixture$samples,
    contrasts = fixture$contrasts,
    options = list(
      normalize = FALSE,
      filter_missing = FALSE,
      remove_outliers = FALSE
    )
  )

  expect_identical(result$counts, fixture$counts)
  expect_named(
    result,
    c("counts", "X", "annot", "prior", "space", "alignment", "options")
  )
  expect_identical(result$alignment$cols, seq_len(ncol(fixture$counts)))
})

test_that("leaf derives plain target and batch metadata", {
  fixture <- make_preprocess_fixture()
  options <- list(
    normalize = FALSE,
    batch.correct.method = "limma"
  )
  result <- playbase.preprocess::pgx.preprocess(
    counts = fixture$counts,
    samples = fixture$samples,
    contrasts = fixture$contrasts,
    options = options
  )

  expect_identical(
    unname(result$options$target),
    unname(apply(fixture$contrasts, 1L, paste, collapse = "_"))
  )
  expect_identical(
    unname(result$options$batch$batch),
    fixture$samples$batch
  )
})

test_that("unknown legacy options fail at the matrix boundary", {
  fixture <- make_preprocess_fixture()
  expect_error(
    playbase.preprocess::pgx.preprocess(
      counts = fixture$counts,
      samples = fixture$samples,
      contrasts = fixture$contrasts,
      options = list(datatype = "RNA-seq")
    ),
    "unknown option"
  )
})

test_that("private count-scale policy supplies explicit leaf inputs", {
  fixture <- make_preprocess_fixture()
  result <- playbase.preprocess::pgx.preprocess(
    counts = fixture$counts,
    samples = fixture$samples,
    contrasts = fixture$contrasts,
    options = list(normalize = FALSE)
  )
  pgx <- list(
    counts = result$counts,
    X = result$X,
    settings = list(preprocess = .pgx_preprocess_metadata(result))
  )
  count_scale <- .pgx_count_scale_matrix(pgx)

  expect_identical(dimnames(count_scale), dimnames(result$X))
  expect_equal(colSums(count_scale), colSums(fixture$counts))
})

test_that("configurable CPM defines empty dense and sparse libraries", {
  counts <- matrix(
    c(0, 0, 1, 2),
    nrow = 2L,
    dimnames = list(c("g1", "g2"), c("empty", "observed"))
  )
  dense <- .pgx_log_cpm(counts, total = 1e6, prior = 1)
  sparse <- .pgx_log_cpm(
    methods::as(Matrix::Matrix(counts, sparse = TRUE), "generalMatrix"),
    total = 1e6,
    prior = 1
  )

  expect_true(all(is.finite(dense)))
  expect_identical(dense[, "empty"], c(g1 = 0, g2 = 0))
  expect_equal(as.matrix(sparse), dense)
  expect_identical(dimnames(sparse), dimnames(counts))
})

test_that("mixed count-scale policy preserves each processed count-like layer", {
  counts <- matrix(
    c(
      10,
      20,
      30,
      20,
      5,
      15,
      25,
      15,
      8,
      12,
      12,
      8,
      0.2,
      0.8,
      0.4,
      0.6
    ),
    nrow = 8L,
    byrow = TRUE,
    dimnames = list(
      c(
        "log:a",
        "log:b",
        "linear:a",
        "linear:b",
        "counts:a",
        "counts:b",
        "meth:a",
        "meth:b"
      ),
      c("s1", "s2")
    )
  )
  processed <- counts
  processed[1:2, ] <- log2(matrix(c(1, 9, 9, 1), 2L, byrow = TRUE) + 1)
  processed[3:4, ] <- matrix(c(2, 8, 8, 2), 2L, byrow = TRUE)
  processed[5:6, ] <- matrix(c(3, 7, 7, 3), 2L, byrow = TRUE)
  processed[7:8, ] <- matrix(c(0.9, 0.1, 0.1, 0.9), 2L, byrow = TRUE)
  dimnames(processed) <- dimnames(counts)
  layers <- rep(c("log", "linear", "counts", "meth"), each = 2L)
  metadata <- list(
    alignment = list(
      rows = lapply(seq_len(nrow(counts)), as.integer),
      cols = seq_len(ncol(counts))
    ),
    space = c(
      log = "log2",
      linear = "linear",
      counts = "counts",
      meth = "beta"
    ),
    prior = c(log = 1, linear = NA, counts = NA, meth = NA),
    layers = layers,
    options = NULL
  )
  pgx <- list(
    counts = counts,
    X = processed,
    settings = list(preprocess = metadata)
  )

  actual <- .pgx_count_scale_matrix(pgx)
  aligned <- playbase.preprocess::pp.alignCounts(
    counts,
    metadata$alignment,
    X = processed
  )
  expected <- aligned
  for (layer in c("log", "linear", "counts")) {
    rows <- which(layers == layer)
    expected[rows, ] <- playbase.preprocess::pp.countScaleMatrix(
      X = processed[rows, , drop = FALSE],
      counts = counts,
      alignment = list(
        rows = metadata$alignment$rows[rows],
        cols = metadata$alignment$cols
      ),
      space = if (layer == "linear") "counts" else metadata$space[[layer]],
      prior = metadata$prior[[layer]]
    )
  }

  expect_identical(dimnames(actual), dimnames(processed))
  expect_equal(actual, expected)
  expect_false(isTRUE(all.equal(actual[1:6, ], aligned[1:6, ])))
  expect_identical(actual[7:8, ], aligned[7:8, ])
})

test_that("createPGX options accept one batch method per layer", {
  counts <- matrix(1:4, 2, dimnames = list(c("gx:a", "px:b"), c("s1", "s2")))
  opts <- .pgx_preprocess_options(
    list(norm_method = list(gx = "CPM", px = "maxMedian")),
    counts,
    norm_method = "CPM",
    average.duplicated = FALSE,
    batch.correct.method = list(gx = "limma", px = "no_batch_correct")
  )
  expect_identical(opts$batch.correct.method, c(gx = "limma", px = "no_batch_correct"))
  expect_identical(opts$norm_method, c(gx = "CPM", px = "maxMedian"))
  expect_error(
    .pgx_preprocess_options(NULL, counts, "CPM", FALSE, c("limma", "SVA")),
    "one per named layer"
  )
})

test_that("createPGX options pass aggregation keys through untouched", {
  counts <- matrix(1:4, 2, dimnames = list(c("gx:a", "px:b"), c("s1", "s2")))
  opts <- .pgx_preprocess_options(
    list(
      dedup = "aggregate",
      dedup_by = c(gx = "symbol", px = "none"),
      dedup_method = c(gx = "mean", px = "robustSummary")
    ),
    counts,
    norm_method = "CPM",
    average.duplicated = TRUE,
    batch.correct.method = "no_batch_correct"
  )
  expect_identical(opts$dedup, "aggregate")
  expect_identical(opts$dedup_by, c(gx = "symbol", px = "none"))
  expect_identical(opts$dedup_method, c(gx = "mean", px = "robustSummary"))

  legacy <- .pgx_preprocess_options(
    list(normalize = FALSE),
    counts,
    norm_method = "CPM",
    average.duplicated = TRUE,
    batch.correct.method = "no_batch_correct"
  )
  expect_identical(legacy$dedup, "average")
  expect_null(legacy$dedup_by)
  expect_null(legacy$dedup_method)
})

test_that("createPGX aggregates X by symbol while counts keep source rows", {
  ids <- c("P1_pepA", "P1_pepB", "P2_pepC")
  counts <- matrix(
    c(10, 20, 30, 40, 20, 30, 40, 50, 5, 10, 15, 20),
    nrow = 3L,
    byrow = TRUE,
    dimnames = list(ids, paste0("S", 1:4))
  )
  samples <- data.frame(
    group = c("a", "a", "b", "b"),
    row.names = colnames(counts)
  )
  contrasts <- matrix(
    samples$group,
    ncol = 1L,
    dimnames = list(colnames(counts), "b_vs_a")
  )
  annot <- data.frame(symbol = c("P1", "P1", "P2"), row.names = ids)
  ## Rows arrive out of counts order; symbols must still follow source rows.
  pgx <- suppressMessages(playbase::pgx.createPGX(
    counts = counts,
    samples = samples,
    contrasts = contrasts,
    organism = "No organism",
    datatype = "proteomics",
    annot_table = annot[rev(ids), , drop = FALSE],
    preprocess = list(
      input_space = "counts",
      output_space = "log2",
      normalize = FALSE,
      normalize_args = list(prior = 1),
      dedup = "aggregate",
      dedup_by = "symbol",
      dedup_method = "robustSummary"
    ),
    add.gmt = FALSE,
    filter.genes = FALSE,
    only.known = FALSE,
    only.proteincoding = FALSE,
    convert.hugo = FALSE,
    prune.samples = FALSE
  ))

  expect_identical(pgx$counts, counts)
  expect_identical(nrow(pgx$X), 2L)
  expect_identical(rownames(pgx$X), c("P1_pepA", "P2_pepC"))
  expect_true(all(rownames(pgx$X) %in% rownames(pgx$genes)))
  expect_identical(pgx$settings$options$dedup_method, "robustSummary")
  expect_identical(
    pgx$settings$preprocess$alignment$rows,
    list(c(1L, 2L), 3L)
  )
  expect_equal(pgx$X["P2_pepC", ], log2(counts["P2_pepC", ] + 1))
})

test_that("processed rows survive only when every source row is kept", {
  rows_for <- getFromNamespace(".pgx_rows_for_source_rows", "playbase")
  meta <- function(rows) list(alignment = list(rows = rows))
  ## Single rows, averaged groups, and an order unlike the source order.
  rows <- list(c(1L, 2L), 5L, c(3L, 6L), 4L)

  expect_identical(rows_for(meta(rows), 1:6), 1:4)
  expect_identical(rows_for(meta(rows), c(6L, 5L, 3L, 1L)), 2:3)
  expect_identical(rows_for(meta(rows), integer()), integer())
  expect_identical(rows_for(meta(list()), 1:6), integer())
})
