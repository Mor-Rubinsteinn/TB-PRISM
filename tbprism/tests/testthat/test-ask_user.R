# Regression tests for a bug found in the 2026-08-27 review: in a
# non-interactive session, ask_user() used to silently return "" for a
# text prompt, silently pick the first option for a choice prompt, or
# crash with an unhelpful "Invalid selection." - depending on the prompt
# type and the environment's GUI backend. It now fails loudly and
# consistently via log_abort(), whose actual thrown condition carries no
# message (log_abort logs the real message, then stop("")) - so these
# check the logged output, not the condition message. These tests run
# non-interactively (as all testthat runs do), so interactive() is
# reliably FALSE here.

test_that("ask_user aborts with a clear logged message for a plain text prompt", {
  log = local_log_capture()
  expect_error(ask_user(msg = "Please enter sequencing run name"))
  expect_true(any(grepl("non-interactively", log())))
})

test_that("ask_user aborts with a clear logged message for a choice prompt", {
  log = local_log_capture()
  expect_error(ask_user(msg = "Include failed samples?", options = c("No", "Yes")))
  expect_true(any(grepl("non-interactively", log())))
})

test_that("ask_user aborts with a clear logged message for a date prompt", {
  log = local_log_capture()
  expect_error(ask_user(msg = "Please enter sequencing date", datatype = "date"))
  expect_true(any(grepl("non-interactively", log())))
})
