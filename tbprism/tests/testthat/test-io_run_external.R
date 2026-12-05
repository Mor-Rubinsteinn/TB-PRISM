# Regression test for a bug found in the 2026-08-27 review: io_run_external()
# had no way to bound how long an external command could run, so a hung
# tool (waiting on stdin, a network filesystem stall) could block an
# unattended job indefinitely.

test_that("io_run_external's default (no timeout) behaves as before", {
  result = io_run_external(cmd = "echo", args = "hello")

  expect_equal(result$status, 0)
  expect_equal(result$output, "hello")
})

test_that("io_run_external kills a hung command once its timeout is exceeded", {
  # suppressWarnings(): system2() itself raises a "timed out" warning,
  # which isn't what this test checks - the status is
  result = suppressWarnings(io_run_external(cmd = "sleep", args = "5", timeout = 1))

  expect_true(result$status != 0)
})

test_that("a failing command returns its status without R's 'had status' warning", {
  expect_no_warning(res <- io_run_external("bash", c("-c", shQuote("echo out; exit 1")),
                                           verbose = FALSE))
  expect_equal(res$status, 1)
  expect_equal(res$output[1], "out")
})
