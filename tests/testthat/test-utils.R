#' Test for mem.proc
test_that("mem.proc returns default value on non-Linux systems", {
  # Skip test if running on Linux
  if (Sys.info()["sysname"] == "Linux") {
    skip("Test not applicable on Linux systems")
  }

  # Test function
  result <- mem.proc()

  # Check result
  expect_equal(result, "[? MB]")
})

#' Test for info
#'
#'

#' Test for dbg


#' Test for reorder_uniprots
test_that("reorder_uniprots tolerates spaces around ';' (client bug)", {
  # Swiss-Prot (Q02978) must outrank TrEMBL (I3L1P8) regardless of spacing.
  expect_equal(reorder_uniprots("I3L1P8;Q02978")$feature, "Q02978;I3L1P8")
  expect_equal(reorder_uniprots("I3L1P8; Q02978")$feature, "Q02978;I3L1P8")
  expect_equal(reorder_uniprots("I3L1P8;   Q02978")$feature, "Q02978;I3L1P8")
  expect_equal(reorder_uniprots(" I3L1P8 ; Q02978 ")$feature, "Q02978;I3L1P8")
})

test_that("ai.ask returns the omicsai response text and propagates failures", {
  testthat::local_mocked_bindings(
    omicsai_gen_text = function(template, params = NULL, config = NULL, cache = NULL) {
      list(text = paste("answer:", template))
    },
    .package = "omicsai"
  )
  expect_equal(ai.ask("why", model = "x"), "answer: why")

  testthat::local_mocked_bindings(
    omicsai_gen_text = function(...) stop("provider down"),
    .package = "omicsai"
  )
  expect_error(ai.ask("why", model = "x"), "provider down")
})
