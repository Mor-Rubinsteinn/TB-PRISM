test_that("already_in_ca_decide falls back to 'replace' for ask_user when nobody answers", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt, timeout_sec = 300) NA_character_)
  log = local_log_capture()
  # a second column avoids R's single-column data.frame row-subsetting
  # drop-to-vector behavior
  metadata = data.frame(ID = c("S1", "S2"), LibNumber = c("L1", "L1"),
                        stringsAsFactors = FALSE)
  # A real, existing directory: ask_user_already_ca() itself short-circuits
  # (without ever asking) when none of prev_dir's paths actually exist, so
  # a fake path here would never reach the ask/no-answer logic under test.
  prev_dir = list(S1 = withr::local_tempdir())

  result = already_in_ca_decide(metadata, prev_dir, already_in_ca = "ask_user")

  # "replace" keeps every sample (both S1 and S2 proceed, overwriting any
  # previous comparative-analysis results for S1)
  expect_equal(sort(result$ID), c("S1", "S2"))
  expect_true(any(grepl("nobody.*answered", log())))
})

test_that("already_in_ca_decide asks (and honors a real answer) even though interactive() is FALSE", {
  # Confirms the tryCatch only catches the no-answer condition, not a real
  # answer - the 2026-09-18 bug this guards against was that a stale
  # !interactive() check skipped asking entirely even when a real stdin
  # answer (e.g. `docker run -i`) was available. "2" ("Yes") to both the
  # initial question and its confirmation replaces S1 without recursing.
  testthat::local_mocked_bindings(read_stdin_line = function(prompt, timeout_sec = 300) "2")
  log = local_log_capture()
  metadata = data.frame(ID = c("S1", "S2"), LibNumber = c("L1", "L1"),
                        stringsAsFactors = FALSE)
  prev_dir = list(S1 = withr::local_tempdir())

  result = already_in_ca_decide(metadata, prev_dir, already_in_ca = "ask_user")

  expect_equal(sort(result$ID), c("S1", "S2"))
  expect_false(any(grepl("nobody.*answered", log())))
})

test_that("already_in_ca_decide 'skip' excludes samples already present", {
  # a second column avoids R's single-column data.frame row-subsetting
  # drop-to-vector behavior
  metadata = data.frame(ID = c("S1", "S2"), LibNumber = c("L1", "L1"),
                        stringsAsFactors = FALSE)
  prev_dir = list(S1 = "/old/dir")

  result = already_in_ca_decide(metadata, prev_dir, already_in_ca = "skip")

  expect_equal(result$ID, "S2")
})

test_that("already_in_ca defaults to ask_user in the shipped parameters.yml", {
  params = yaml::read_yaml(system.file("dependencies", "parameters.yml",
                                       package = "tbprism"))
  expect_identical(params$already_in_ca, "ask_user")
})

test_that("ask_user_already_ca keeps every sample, without asking, when prev_dir is empty", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt, timeout_sec = 300)
    stop("should not ask"))
  expect_identical(ask_user_already_ca(ids = c("S1", "S2"), prev_dir = list()),
                   c("S1", "S2"))
})
