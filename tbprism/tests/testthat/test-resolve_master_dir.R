# resolve_master_dir() is load_config()'s hook for prompting a fresh
# install for a real master_dir the first time it finds dirs.yml's tracked
# placeholder (or a path that no longer exists), instead of silently
# proceeding with a value that only fails much later.
#
# ask_user() can genuinely ask over stdin even when interactive() is FALSE
# (e.g. `docker run -i`) - see ask_user.R - so resolve_config_path() (which
# this calls into) always tries asking now rather than assuming a
# non-interactive session means nobody's there. read_stdin_line() is
# mocked to NA_character_ ("nobody answered") below rather than left to
# really touch stdin, matching test-ask_user.R's own reasoning: a real
# stdin read (this mechanism shells out to a bash subprocess) has been
# confirmed to corrupt stdin state for later, unrelated test files in the
# same devtools::test() session.
test_that("resolve_master_dir returns an already-real, non-placeholder directory unchanged", {
  real_dir = withr::local_tempdir()
  expect_equal(resolve_master_dir(real_dir), real_dir)
})

test_that("resolve_master_dir aborts with a clear message for the tracked placeholder", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt, timeout_sec = 300) NA_character_)
  log = local_log_capture()
  expect_error(resolve_master_dir("/path/to/master_dir"))
  expect_true(any(grepl("TB_PRISM_MASTER_DIR", log())))
})

test_that("resolve_master_dir aborts with a clear message for a nonexistent directory", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt, timeout_sec = 300) NA_character_)
  log = local_log_capture()
  missing_dir = file.path(withr::local_tempdir(), "does_not_exist")
  expect_error(resolve_master_dir(missing_dir))
  expect_true(any(grepl("TB_PRISM_MASTER_DIR", log())))
})

test_that("TB_PRISM_MASTER_DIR pointing at a missing directory stops the run with a clear message", {
  missing = file.path(withr::local_tempdir(), "test_master_dir")
  withr::local_envvar(TB_PRISM_MASTER_DIR = missing)
  log = local_log_capture()
  expect_error(load_config(pipeline_dir = system.file(package = "tbprism"),
                           need_kraken_database = FALSE))
  expect_true(any(grepl(paste("TB_PRISM_MASTER_DIR is set to", missing), log(), fixed = TRUE)))
  expect_false(dir.exists(missing))
})
