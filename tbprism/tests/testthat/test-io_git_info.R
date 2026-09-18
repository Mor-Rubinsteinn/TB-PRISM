# Regression test for a bug found in the 2026-08-27 review: an unusual
# git log format/locale (no line starting with "Date: ") crashed with a
# low-level "NA/NaN argument" error instead of falling back gracefully
# like every other failure mode here already did.
#
# Then on 2026-09-18: a real, user-visible warning ("running command
# '...' had status 128") on every Docker run, from two separate bugs -
# dir.exists(gitdir) alone doesn't mean gitdir/.git exists (gitdir itself,
# e.g. /opt/tbprism in the built image, genuinely does exist even though
# .dockerignore deliberately excludes .git from the image), and
# system(cmd, intern = TRUE) failing raises a WARNING, not an error, so
# tryCatch's error handler alone never saw it. Both fixed; the "no
# commits" test below used to paper over the second bug by wrapping the
# call itself in suppressWarnings() - now asserts no warning happens at
# all, which is the actual fix.

test_that("git_version falls back gracefully when gitdir doesn't exist", {
  result = git_version(file.path(withr::local_tempdir(), "not_a_repo"))

  expect_equal(result, c("commit unknown", "Author: unknown", "Date: unknown"))
})

test_that("git_version falls back gracefully, without warning, when gitdir exists but has no .git (e.g. the Docker image)", {
  gitdir = withr::local_tempdir()  # exists, but nothing has run `git init` here

  expect_no_warning(result <- git_version(gitdir))
  expect_equal(result, c("commit unknown", "Author: unknown", "Date: unknown"))
})

test_that("git_version falls back gracefully, without warning, on a real repo with no commits", {
  td = withr::local_tempdir()
  suppressWarnings(system(paste("git init -q", shQuote(td)), ignore.stderr = TRUE))

  expect_no_warning(result <- git_version(td))
  expect_equal(result, c("commit unknown", "Author: unknown", "Date: unknown"))
})

test_that("git_tag returns NULL, without warning, when gitdir exists but has no .git", {
  gitdir = withr::local_tempdir()

  expect_no_warning(result <- git_tag(gitdir))
  expect_null(result)
})
