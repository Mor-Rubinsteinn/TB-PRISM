# resolve_master_dir() is load_config()'s hook for prompting a fresh
# install for a real master_dir the first time it finds dirs.yml's tracked
# placeholder (or a path that no longer exists), instead of silently
# proceeding with a value that only fails much later. These tests run
# non-interactively (as all testthat runs do), so interactive() is
# reliably FALSE here - the actual interactive prompt-and-persist-to-
# ~/.Renviron path isn't exercised by this suite, matching how
# test-ask_user.R (which resolve_master_dir() itself calls into) only
# tests the non-interactive abort path for the same reason.

test_that("resolve_master_dir returns an already-real, non-placeholder directory unchanged", {
  real_dir = withr::local_tempdir()
  expect_equal(resolve_master_dir(real_dir), real_dir)
})

test_that("resolve_master_dir aborts with a clear message for the tracked placeholder", {
  log = local_log_capture()
  expect_error(resolve_master_dir("/path/to/master_dir"))
  expect_true(any(grepl("TB_PRISM_MASTER_DIR", log())))
})

test_that("resolve_master_dir aborts with a clear message for a nonexistent directory", {
  log = local_log_capture()
  missing_dir = file.path(withr::local_tempdir(), "does_not_exist")
  expect_error(resolve_master_dir(missing_dir))
  expect_true(any(grepl("TB_PRISM_MASTER_DIR", log())))
})
