# Regression test for the 2026-09-18 fix: step_map.R/step_MTBseq.R used to
# skip calling ask_user_mtbseq_samples() entirely whenever !interactive(),
# even with a real stdin answer available (e.g. `docker run -i`). Now they
# always call it and only fall back (in a tryCatch around this function,
# not tested here - see test-filter_by_cover.R and
# test-already_in_ca_decide.R for the identical pattern) if nobody answers.

test_that("ask_user_mtbseq_samples raises a catchable condition when nobody answers", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt, timeout_sec = 300) NA_character_)

  err = tryCatch({
    ask_user_mtbseq_samples(id = c("S1", "S2"), good = c(TRUE, FALSE), failed_msg = c("", "low coverage"))
    NULL
  }, tbprism_ask_user_no_answer = function(e) e)

  expect_s3_class(err, "tbprism_ask_user_no_answer")
})

test_that("ask_user_mtbseq_samples asks (and honors a real answer) even though interactive() is FALSE", {
  # "2" ("Yes") to both the initial question and its confirmation includes
  # the failed sample without recursing.
  testthat::local_mocked_bindings(read_stdin_line = function(prompt, timeout_sec = 300) "2")

  result = ask_user_mtbseq_samples(id = c("S1", "S2"), good = c(TRUE, FALSE),
                                   failed_msg = c("", "low coverage"))

  expect_equal(sort(result), c("S1", "S2"))
})
