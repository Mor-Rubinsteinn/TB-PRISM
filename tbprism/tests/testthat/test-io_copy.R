# Regression test for a bug found in the 2026-08-27 review: copying a
# directory both recursed over its children manually AND called
# file.copy(..., recursive = TRUE) on the whole directory again
# afterward, copying everything twice.

test_that("io_copy copies a directory's contents exactly once, directly into the destination", {
  src = withr::local_tempdir()
  dir.create(file.path(src, "sub"))
  writeLines("a", file.path(src, "f1.txt"))
  writeLines("b", file.path(src, "sub", "f2.txt"))
  dest = withr::local_tempdir()

  io_copy(src, dest)

  # The old bug additionally ran file.copy(src, dest, recursive = TRUE)
  # after the manual per-child copy, which - since dest already existed -
  # nests a second copy of the whole source tree at dest/<basename(src)>/
  # alongside the correct flat copy.
  expect_equal(sort(list.files(dest, recursive = TRUE)), c("f1.txt", "sub/f2.txt"))
  expect_false(dir.exists(file.path(dest, basename(src))))
  expect_equal(readLines(file.path(dest, "f1.txt")), "a")
})

test_that("io_copy copies a single file", {
  src = withr::local_tempdir()
  f = file.path(src, "f.txt")
  writeLines("x", f)
  dest = file.path(withr::local_tempdir(), "f_copy.txt")

  result = io_copy(f, dest)

  expect_true(result)
  expect_equal(readLines(dest), "x")
})

test_that("io_copy warns and returns FALSE for a source that doesn't exist", {
  log = local_log_capture()

  result = io_copy(file.path(withr::local_tempdir(), "missing"), withr::local_tempdir())

  expect_false(result)
  expect_true(any(grepl("no such file", log())))
})
