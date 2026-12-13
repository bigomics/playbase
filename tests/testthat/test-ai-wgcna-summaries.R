test_that("WGCNA module titles use the configured AI runner for both slots", {
  previous <- list(summary = "Edited summary", title = "Edited title", edited = TRUE)
  standard <- list(MEblue = list(summary = "Standard summary"), MEgrey = previous)
  multi <- list(GXblue = list(summary = "Multi-omics summary"))
  calls <- list()
  credentials <- function(...) stop("no live provider calls in this test")
  testthat::local_mocked_bindings(
    .wgcna_summarize_modules = function(...) standard,
    .wgcna_mox_summarize = function(...) multi,
    .ai_report_run_prompt = function(bp, ai) {
      expect_identical(ai$credentials, credentials)
      expect_identical(ai$llm_model, "configured-model")
      calls[[length(calls) + 1L]] <<- bp$board
      list(report = paste("Title for", bp$board))
    }
  )

  result <- pgx.update_wgcna_summaries(
    list(wgcna = list(), wgcna_mox = list(),
         ai = list(wgcna = list(extras = list(MEgrey = previous)))),
    ai = list(llm_model = "configured-model", credentials = credentials)
  )
  expect_identical(calls, list("Standard summary", "Multi-omics summary"))
  expect_identical(result$ai$wgcna$extras$MEgrey, previous)
  expect_identical(result$ai$wgcna$extras$MEblue,
                   list(summary = "Standard summary", title = "Title for Standard summary"))
  expect_identical(result$ai$wgcna_mox$extras$GXblue$title, "Title for Multi-omics summary")
})

test_that("WGCNA title failures obey on_error without dropping summaries", {
  testthat::local_mocked_bindings(
    .wgcna_summarize_modules = function(...) {
      list(MEblue = list(summary = "Unavailable"), MEbrown = list(summary = "Available"))
    },
    .ai_report_run_prompt = function(bp, ai) {
      if (bp$board == "Unavailable") stop("title service unavailable")
      list(report = "Available module title")
    }
  )
  pgx <- list(wgcna = list())
  expect_no_warning(result <- pgx.update_wgcna_summaries(pgx, list(on_error = "skip")))
  expect_identical(result$ai$wgcna$extras$MEblue, list(summary = "Unavailable"))
  expect_identical(result$ai$wgcna$extras$MEbrown$title, "Available module title")
  expect_warning(pgx.update_wgcna_summaries(pgx, list(on_error = "warn")),
                 "title for module 'MEblue' failed: title service unavailable", fixed = TRUE)
  expect_error(pgx.update_wgcna_summaries(pgx, list(on_error = "abort")),
               "title for module 'MEblue' failed: title service unavailable", fixed = TRUE)
})
