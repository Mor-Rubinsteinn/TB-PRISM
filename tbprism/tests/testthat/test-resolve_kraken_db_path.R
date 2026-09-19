# resolve_kraken_db_path() mirrors resolve_master_dir() (both built on the
# shared resolve_config_path()) for parameters.yml's kraken_db_path: prompts
# once for a real, already-built Kraken2 database the first time it finds
# the tracked placeholder or a directory that isn't actually a database,
# instead of silently proceeding with a value that would only fail deep
# inside kraken2 itself. See test-resolve_master_dir.R for why the abort
# tests below mock read_stdin_line to NA_character_ ("nobody answered")
# rather than really touch stdin.

test_that("resolve_kraken_db_path returns an already-real database directory unchanged", {
  real_db = withr::local_tempdir()
  file.create(file.path(real_db, "hash.k2d"))
  expect_equal(resolve_kraken_db_path(real_db), real_db)
})

test_that("resolve_kraken_db_path aborts with a clear message for the tracked placeholder", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt, timeout_sec = 300) NA_character_)
  log = local_log_capture()
  expect_error(resolve_kraken_db_path("/path/to/kraken2_db"))
  expect_true(any(grepl("TB_PRISM_KRAKEN_DB", log())))
})

test_that("resolve_kraken_db_path aborts for a directory that exists but isn't a real database", {
  testthat::local_mocked_bindings(read_stdin_line = function(prompt, timeout_sec = 300) NA_character_)
  log = local_log_capture()
  not_a_db = withr::local_tempdir()
  expect_error(resolve_kraken_db_path(not_a_db))
  expect_true(any(grepl("TB_PRISM_KRAKEN_DB", log())))
})
