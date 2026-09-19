# Regression test for the 2026-08-27 review: "ask_user" policies fall back
# to a sensible default (with a logged warning) when nobody answers,
# instead of aborting the whole run over an ordinary QC event.
#
# Then on 2026-09-18: falling back used to be triggered by !interactive()
# alone, which meant it never even tried asking over stdin - even with a
# real answer available (e.g. `docker run -i`). Now it always tries first
# and only falls back if the attempt genuinely gets no answer.

test_that("filter_by_cover falls back to 'skip' for ask_user when nobody answers", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt, timeout_sec = 300) NA_character_)
  log = local_log_capture()
  metadata = data.frame(ID = c("S1", "S2", "S3"), LibNumber = c("L1", "L1", "L1"),
                        stringsAsFactors = FALSE)
  statistics = data.frame(SampleID = c("S1", "S2", "S3"), LibraryID = c("L1", "L1", "L1"),
                          `(Any) Coverage median` = c(5, 50, 60), check.names = FALSE)

  result = filter_by_cover(metadata, statistics, min_cover = 25, include_policy = "ask_user")

  expect_equal(sort(result$ID), c("S2", "S3"))
  expect_true(any(grepl("nobody.*answered", log())))
})

test_that("filter_by_cover asks (and honors a real answer) even though interactive() is FALSE", {
  # "2" ("Yes") to both the initial question and its confirmation includes
  # the low-coverage sample without recursing.
  testthat::local_mocked_bindings(read_stdin_line = function(prompt, timeout_sec = 300) "2")
  log = local_log_capture()
  metadata = data.frame(ID = c("S1", "S2", "S3"), LibNumber = c("L1", "L1", "L1"),
                        stringsAsFactors = FALSE)
  statistics = data.frame(SampleID = c("S1", "S2", "S3"), LibraryID = c("L1", "L1", "L1"),
                          `(Any) Coverage median` = c(5, 50, 60), check.names = FALSE)

  result = filter_by_cover(metadata, statistics, min_cover = 25, include_policy = "ask_user")

  expect_equal(sort(result$ID), c("S1", "S2", "S3"))
  expect_false(any(grepl("nobody.*answered", log())))
})

test_that("filter_by_cover with explicit skip policy behaves the same, without a fallback warning", {
  log = local_log_capture()
  metadata = data.frame(ID = c("S1", "S2"), LibNumber = c("L1", "L1"), stringsAsFactors = FALSE)
  statistics = data.frame(SampleID = c("S1", "S2"), LibraryID = c("L1", "L1"),
                          `(Any) Coverage median` = c(5, 50), check.names = FALSE)

  result = filter_by_cover(metadata, statistics, min_cover = 25, include_policy = "skip")

  expect_equal(result$ID, "S2")
  expect_false(any(grepl("nobody.*answered", log())))
})
