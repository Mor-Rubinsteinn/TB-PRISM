# Runs that don't include read_taxonomy (e.g. resistance only) have no use
# for a Kraken2 database, so load_config(need_kraken_database = FALSE) must
# not look one up - and so must not abort in a non-interactive session where
# parameters.yml still holds its placeholder and TB_PRISM_KRAKEN_DB is unset.
# run_pipeline() passes "read_taxonomy" %in% steps.

test_that("with need_kraken_database = FALSE, an unusable Kraken database is not an error", {
  withr::local_envvar(TB_PRISM_MASTER_DIR = withr::local_tempdir(),
                      TB_PRISM_KRAKEN_DB = NA)
  testthat::local_mocked_bindings(read_stdin_line = function(prompt, timeout_sec = 300) NA_character_)

  config = load_config(pipeline_dir = system.file(package = "tbprism"),
                       need_kraken_database = FALSE)

  expect_equal(config$parameters$kraken_db_path, "/path/to/kraken2_db")   # placeholder, untouched
})

test_that("with need_kraken_database = FALSE, TB_PRISM_KRAKEN_DB is ignored", {
  withr::local_envvar(TB_PRISM_MASTER_DIR = withr::local_tempdir(),
                      TB_PRISM_KRAKEN_DB = "/somewhere/else")

  config = load_config(pipeline_dir = system.file(package = "tbprism"),
                       need_kraken_database = FALSE)

  expect_false(identical(config$parameters$kraken_db_path, "/somewhere/else"))
})

test_that("by default the Kraken database is still resolved: the env var wins, and the placeholder aborts", {
  withr::local_envvar(TB_PRISM_MASTER_DIR = withr::local_tempdir(),
                      TB_PRISM_KRAKEN_DB = "/somewhere/else")
  config = load_config(pipeline_dir = system.file(package = "tbprism"))
  expect_equal(config$parameters$kraken_db_path, "/somewhere/else")

  withr::local_envvar(TB_PRISM_KRAKEN_DB = NA)
  testthat::local_mocked_bindings(read_stdin_line = function(prompt, timeout_sec = 300) NA_character_)
  log = local_log_capture()
  expect_error(load_config(pipeline_dir = system.file(package = "tbprism")))
  expect_true(any(grepl("TB_PRISM_KRAKEN_DB", log())))
})
