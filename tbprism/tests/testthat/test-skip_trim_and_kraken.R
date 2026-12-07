# quality_trim_policy and read_taxonomy_policy: "skip" turns off trimming
# and Kraken2. The later steps must then work from the raw reads and treat
# the species as not checked, instead of failing on files that were never
# made.

# kraken_db = FALSE leaves no Kraken2 database configured.
skip_test_config = function(..., kraken_db = TRUE, envir = parent.frame()) {
  master_dir = withr::local_tempdir(.local_envir = envir)
  kraken_dir = NA
  if (kraken_db) {
    kraken_dir = withr::local_tempdir(.local_envir = envir)
    file.create(file.path(kraken_dir, "hash.k2d"))
  }
  withr::local_envvar(TB_PRISM_MASTER_DIR = master_dir, TB_PRISM_KRAKEN_DB = kraken_dir,
                      .local_envir = envir)
  load_config(pipeline_dir = system.file(package = "tbprism"), overrides = c(...))
}

skip_test_project = function(envir = parent.frame()) {
  project_dir = withr::local_tempdir(.local_envir = envir)
  fq = file.path(project_dir, "Fastqfiles")
  dir.create(fq)
  raw = file.path(fq, c("S1_L1_R1.fq.gz", "S1_L1_R2.fq.gz"))
  file.create(raw)
  io_write_tsv(data.frame(ID = "S1", LibNumber = "L1",
                          R1_raw_file = raw[1], R2_raw_file = raw[2],
                          Failed_reason = ""),
               file.path(project_dir, "sample_info.tsv"))
  project_dir
}

test_that("the two policies are in parameters.yml, default to run, and reject other values", {
  config = skip_test_config()
  expect_equal(config$parameters$quality_trim_policy, "run")
  expect_equal(config$parameters$read_taxonomy_policy, "run")
  expect_error(skip_test_config("quality_trim_policy=no"))
  expect_error(skip_test_config("read_taxonomy_policy=off"))
})

test_that("quality_trim_policy=skip trims nothing and points the later steps at the raw reads", {
  config = skip_test_config("quality_trim_policy=skip")
  project_dir = skip_test_project()

  metadata = suppressWarnings(step_quality_trim(config, project_dir))

  expect_equal(metadata$R1_trimmed, metadata$R1_raw_file)
  expect_equal(metadata$R2_trimmed, metadata$R2_raw_file)
  saved = io_read_table(file.path(project_dir, "sample_info.tsv"))
  expect_equal(saved$R1_trimmed, saved$R1_raw_file)
  expect_false(dir.exists(file.path(project_dir, config$dirs$this_project$trimmed_dir)))
})

test_that("read_taxonomy_policy=skip needs no Kraken2 database", {
  # TB_PRISM_KRAKEN_DB is unset and parameters.yml holds the placeholder;
  # with Kraken2 on, loading the config asks for a database and, with
  # nobody to answer, aborts.
  testthat::local_mocked_bindings(read_stdin_line = function(prompt, timeout_sec = 300) NA_character_)
  expect_error(skip_test_config(kraken_db = FALSE))
  config = skip_test_config("read_taxonomy_policy=skip", kraken_db = FALSE)
  expect_equal(config$parameters$kraken_db_path, "/path/to/kraken2_db")
})

test_that("read_taxonomy_policy=skip runs no Kraken2 and leaves the species unchecked", {
  config = skip_test_config("read_taxonomy_policy=skip")
  project_dir = skip_test_project()

  metadata = suppressWarnings(step_read_taxonomy(config, project_dir))

  expect_equal(metadata$top_species, "")
  summary_file = file.path(project_dir, config$dirs$this_project$read_taxonomy_dir,
                           config$filenames$kraken_summary$summary_file)
  expect_false(file.exists(summary_file))
  expect_null(read_project_kraken_summary(project_dir, config))
  # Nothing added to master_dir's table of all Kraken2 results.
  expect_length(list.files(config$dirs$master_dir, recursive = TRUE), 0)
})

test_that("without a Kraken2 summary every sample passes the species check", {
  metadata = data.frame(ID = c("S1", "S2"))
  x = is_mtbc(metadata, NULL, kraken_cutoffs = list())
  expect_equal(x$good, c(TRUE, TRUE))
  expect_equal(x$failed, c("", ""))
})

test_that("without a Kraken2 summary the report says the species was not checked", {
  metadata = data.frame(ID = c("S1", "S2"))
  x = get_taxonomy_info(metadata, kraken = NULL, mix_cutoff = list())
  expect_equal(nrow(x), 2)
  expect_equal(x$species, rep("Not checked (Kraken2 skipped)", 2))
  expect_equal(x$comment, c("", ""))
  expect_true("sub-species" %in% names(x))
})
