# Regression test for the 2026-08-27 review: "ask_user" policies now fall
# back to a sensible default (with a logged warning) in a non-interactive
# session, instead of aborting the whole run over an ordinary QC event.

test_that("filter_by_cover falls back to 'skip' for ask_user in a non-interactive session", {
  log = local_log_capture()
  metadata = data.frame(ID = c("S1", "S2", "S3"), LibNumber = c("L1", "L1", "L1"),
                        stringsAsFactors = FALSE)
  statistics = data.frame(SampleID = c("S1", "S2", "S3"), LibraryID = c("L1", "L1", "L1"),
                          `(Any) Coverage median` = c(5, 50, 60), check.names = FALSE)

  result = filter_by_cover(metadata, statistics, min_cover = 25, include_policy = "ask_user")

  expect_equal(sort(result$ID), c("S2", "S3"))
  expect_true(any(grepl("not interactive", log())))
})

test_that("filter_by_cover with explicit skip policy behaves the same, without a fallback warning", {
  log = local_log_capture()
  metadata = data.frame(ID = c("S1", "S2"), LibNumber = c("L1", "L1"), stringsAsFactors = FALSE)
  statistics = data.frame(SampleID = c("S1", "S2"), LibraryID = c("L1", "L1"),
                          `(Any) Coverage median` = c(5, 50), check.names = FALSE)

  result = filter_by_cover(metadata, statistics, min_cover = 25, include_policy = "skip")

  expect_equal(result$ID, "S2")
  expect_false(any(grepl("not interactive", log())))
})
