# Regression test for a bug found in the 2026-08-27 review: file.rename()'s
# return value was never checked, so a failed rename (e.g. a cross-device
# link) was silently ignored and the pipeline proceeded as if it worked.

test_that("io_rename moves a file successfully", {
  td = withr::local_tempdir()
  old = file.path(td, "old.txt")
  writeLines("data", old)
  new = file.path(td, "new.txt")

  io_rename(old_names = old, new_names = new, step_name = "test")

  expect_false(file.exists(old))
  expect_true(file.exists(new))
  expect_equal(readLines(new), "data")
})

test_that("io_rename aborts loudly when the rename actually fails", {
  td = withr::local_tempdir()
  log = local_log_capture()
  old = file.path(td, "old.txt")
  writeLines("data", old)
  blocked_dir = file.path(td, "blocked")
  dir.create(blocked_dir)
  Sys.chmod(blocked_dir, "0500")
  withr::defer(Sys.chmod(blocked_dir, "0700"))

  # suppressWarnings(): the underlying file.rename() also raises its own
  # permission-denied warning, which isn't what this test is about
  expect_error(suppressWarnings(io_rename(old_names = old,
                                          new_names = file.path(blocked_dir, "new.txt"),
                                          step_name = "test")))
  expect_true(any(grepl("Failed to rename", log())))
  expect_true(file.exists(old))
})

test_that("io_rename warns and skips a source file that doesn't exist", {
  td = withr::local_tempdir()
  log = local_log_capture()

  io_rename(old_names = file.path(td, "missing.txt"),
           new_names = file.path(td, "new.txt"),
           step_name = "test")

  expect_true(any(grepl("no such file", log())))
  expect_false(file.exists(file.path(td, "new.txt")))
})
