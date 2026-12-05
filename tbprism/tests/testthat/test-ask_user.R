# Regression tests for a bug found in the 2026-08-27 review: in a
# non-interactive session, ask_user() used to silently return "" for a
# text prompt, silently pick the first option for a choice prompt, or
# crash with an unhelpful "Invalid selection." - depending on the prompt
# type and the environment's GUI backend. It failed loudly and
# consistently via log_abort() instead - whose actual thrown condition
# carries no message (log_abort logs the real message, then stop("")) -
# so these check the logged output, not the condition message.
#
# Then on 2026-09-18: that fix assumed a non-interactive session meant
# nobody could possibly answer at all, which turned out to be wrong -
# readline()/svDialogs don't work under Rscript regardless of a real
# terminal being attached, but a human genuinely can answer via stdin
# (e.g. `docker run -i`) even though interactive() reports FALSE.
# ask_user() now only aborts when stdin *also* has nothing to give (see
# read_stdin_line()).
#
# read_stdin_line() is mocked throughout, rather than any test here
# touching the real process stdin - confirmed directly (the hard way)
# that doing so is genuinely unsafe: even just calling ask_user() once
# with expect_error() left the real stdin connection in a state that
# broke unrelated readLines(con = "stdin") calls in *later*, unrelated
# test files run in the same devtools::test() session, and - separately -
# a real stdin left merely open-but-idle (not explicitly closed) makes
# read_stdin_line() block forever, which would hang a real CI run outright
# rather than just fail it. Mocking sidesteps both problems and matches
# this test suite's one other precedent for it (test-io_ensure_mtbseq_ref.R).

test_that("ask_user aborts with a clear logged message for a plain text prompt when nobody answers", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt) NA_character_)
  log = local_log_capture()
  expect_error(ask_user(msg = "Please enter sequencing run name"))
  expect_true(any(grepl("nobody answered", log())))
})

test_that("ask_user aborts with a clear logged message for a choice prompt when nobody answers", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt) NA_character_)
  log = local_log_capture()
  expect_error(ask_user(msg = "Include failed samples?", options = c("No", "Yes")))
  expect_true(any(grepl("nobody answered", log())))
})

test_that("ask_user aborts with a clear logged message for a date prompt when nobody answers", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt) NA_character_)
  log = local_log_capture()
  expect_error(ask_user(msg = "Please enter sequencing date", datatype = "date"))
  expect_true(any(grepl("nobody answered", log())))
})

test_that("ask_user returns a real choice-prompt answer given via stdin", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt) "2")
  result = ask_user(msg = "Pick one", options = c("A", "B"))
  expect_equal(result, "B")
})

test_that("ask_user returns a real text-prompt answer given via stdin", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt) "my_run_name")
  result = ask_user(msg = "Enter run name")
  expect_equal(result, "my_run_name")
})

test_that("ask_user returns a real date-prompt answer given via stdin", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt) "2026-01-15")
  result = ask_user(msg = "Enter date", datatype = "date")
  expect_equal(result, as.Date("2026-01-15"))
})

test_that("ask_user returns a real number-prompt answer given via stdin", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt) "42")
  result = ask_user(msg = "Enter a number", datatype = "number")
  expect_equal(result, 42)
})

# 2026-12: without `docker run -i` a run with a question in it stopped
# ("it just crashed"), e.g. at the default update_policy.resistance:
# ask_user when a re-run sample's result differed from the stored one.
# A question with a default now goes on with it, and says so in the log.
test_that("with a default, an unanswered question returns the default and logs a warning", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt) NA_character_)
  log = local_log_capture()
  expect_equal(ask_user("Replace?", options = c("No", "Yes"), default = "No"), "No")
  expect_true(any(grepl("Nobody answered.*Using the default answer: No", log())))
  expect_equal(ask_user("Sequencing run name?", default = ""), "")
  expect_true(any(grepl("default answer: \\(blank\\)", log())))
  expect_equal(ask_user("Sequencing date?", datatype = "date", default = ""), "")
})

test_that("with a default, a real answer still wins", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt) "2")
  expect_equal(ask_user("Replace?", options = c("No", "Yes"), default = "No"), "Yes")
})

test_that("an unanswered resistance-update question keeps the stored results", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt) NA_character_)
  local_log_capture()
  ids = c("S1", "S2", "S3")
  difflist = list(S1 = "RIF: R -> S", S2 = "INH: S -> R")
  expect_equal(ask_user_update_resistance(ids, msg = "Results differ for these samples", difflist),
               "S3")
})
