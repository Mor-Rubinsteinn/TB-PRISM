# Regression test for a bug found in the 2026-08-27 review: dir.create()
# was called non-recursively with no return check, so it silently
# no-op'd whenever the parent directory didn't exist yet.

test_that("io_create_dirs creates a nested path whose parent doesn't exist yet", {
  td = withr::local_tempdir()
  target = file.path(td, "a", "b", "c")

  io_create_dirs(target)

  expect_true(dir.exists(target))
})

test_that("io_create_dirs creates subdirs under a nested mother_dir", {
  td = withr::local_tempdir()
  mother = file.path(td, "x", "y")

  io_create_dirs(mother, subdirs = c("sub1", "sub2"))

  expect_true(dir.exists(file.path(mother, "sub1")))
  expect_true(dir.exists(file.path(mother, "sub2")))
})

test_that("io_create_dirs errors loudly on a genuine failure", {
  td = withr::local_tempdir()
  Sys.chmod(td, "0500")
  withr::defer(Sys.chmod(td, "0700"))

  # suppressWarnings(): the underlying dir.create() also raises its own
  # permission-denied warning, which isn't what this test is about
  expect_error(suppressWarnings(io_create_dirs(file.path(td, "blocked"))),
              "Failed to create directory")
})
