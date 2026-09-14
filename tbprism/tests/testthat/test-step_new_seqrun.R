# Regression test for a real crash found running the pipeline in a Docker
# container on 2026-09-14: when every file in input_files_list is missing
# (a real, easy mistake - the directory the files actually live in wasn't
# mounted into the container), step_new_seqrun() used to crash with a
# confusing "subscript out of bounds" from deep inside check_pair()
# (table(character(0), character(0)) has no columns to index into) instead
# of a message pointing at the actual problem.

test_that("step_new_seqrun aborts clearly when every input file is missing, instead of crashing", {
  # withr::local_envvar(), not a bare load_config() call: load_config()
  # also resolves master_dir/kraken_db_path (prompting, or aborting
  # non-interactively), which this test has no need to exercise. Both
  # need to satisfy resolve_config_path()'s own validity check to be
  # accepted as already configured (dir.exists() for master_dir; a
  # hash.k2d file for kraken_db_path).
  master_dir = withr::local_tempdir()
  kraken_dir = withr::local_tempdir()
  file.create(file.path(kraken_dir, "hash.k2d"))
  withr::local_envvar(TB_PRISM_MASTER_DIR = master_dir, TB_PRISM_KRAKEN_DB = kraken_dir)
  config = load_config(pipeline_dir = system.file(package = "tbprism"))
  project_dir = withr::local_tempdir()

  log = local_log_capture()
  expect_error(
    step_new_seqrun(
      input_files = c("/nonexistent/26TBS0335_S3_L001_R1_001.fastq.gz",
                      "/nonexistent/26TBS0335_S3_L001_R2_001.fastq.gz"),
      config = config,
      project_dir = project_dir
    )
  )
  expect_true(any(grepl("No valid input FASTQ files found", log())))
})
