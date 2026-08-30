# Regression test for a bug found in the 2026-08-27 review: rotate_log()'s
# default max_size_mb (0.1 MB / 100 KB) looked like a leftover test value
# - it would be exceeded within minutes of any real TRACE-level run,
# rotating away useful log history on almost every invocation.

test_that("rotate_log's default threshold is no longer a tiny leftover test value", {
  expect_gte(formals(rotate_log)$max_size_mb, 10)
})

test_that("rotate_log rotates a file once it exceeds the given threshold", {
  td = withr::local_tempdir()
  logfile = file.path(td, "test.log")
  writeLines(strrep("x", 200), logfile)

  rotate_log(logfile, max_size_mb = 0.0001, backups = 5)

  expect_false(file.exists(logfile))
  expect_length(Sys.glob(paste0(logfile, ".*")), 1)
})

test_that("rotate_log leaves a small file alone", {
  td = withr::local_tempdir()
  logfile = file.path(td, "test.log")
  writeLines("small", logfile)

  rotate_log(logfile, max_size_mb = 10, backups = 5)

  expect_true(file.exists(logfile))
  expect_length(Sys.glob(paste0(logfile, ".*")), 0)
})

test_that("rotate_log keeps only the newest N backups", {
  td = withr::local_tempdir()
  logfile = file.path(td, "test.log")

  for (i in 1:3) {
    writeLines(strrep("x", 200), logfile)
    Sys.sleep(1.1)
    rotate_log(logfile, max_size_mb = 0.0001, backups = 2)
  }

  expect_length(Sys.glob(paste0(logfile, ".*")), 2)
})
