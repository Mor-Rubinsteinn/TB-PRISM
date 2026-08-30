# Regression test for a bug found in the 2026-08-27 review: an unusual
# git log format/locale (no line starting with "Date: ") crashed with a
# low-level "NA/NaN argument" error instead of falling back gracefully
# like every other failure mode here already did.

test_that("git_version falls back gracefully when gitdir doesn't exist", {
  result = git_version(file.path(withr::local_tempdir(), "not_a_repo"))

  expect_equal(result, c("commit unknown", "Author: unknown", "Date: unknown"))
})

test_that("git_version falls back gracefully on a real repo with no commits", {
  td = withr::local_tempdir()
  suppressWarnings(system(paste("git init -q", shQuote(td)), ignore.stderr = TRUE))

  result = suppressWarnings(git_version(td))

  expect_equal(result, c("commit unknown", "Author: unknown", "Date: unknown"))
})
