# Regression test for a real crash found running the pipeline in a Docker
# container on 2026-09-17: several reads of the master comparative-analysis
# sample list (SampleID_ALL) crashed with "cannot open file" instead of a
# clear message when it doesn't exist yet - a master_dir with nothing ever
# added to comparative analysis is a normal state (a fresh install, or
# every sample this run failed the coverage filter), not an error. Fixed
# across step_add_2_comparative_analysis.R, step_find_clusters.R, and
# resolve_sample_group() (this file) by using io_read_table_or_null()
# instead of io_read_table().

test_that("resolve_sample_group aborts clearly (not a low-level file error) when SampleID_ALL doesn't exist yet", {
  ca_dir = withr::local_tempdir()
  sample_ids_file = withr::local_tempfile()
  writeLines(c("S1", "S2"), sample_ids_file)
  config = list(filenames = list(all_sample_ids = "SampleID_ALL"))

  log = local_log_capture()
  expect_error(resolve_sample_group(sample_ids_file, ca_dir, config, "Build MST"))
  expect_true(any(grepl("were not found in", log())))
  expect_true(any(grepl("S1, S2", log(), fixed = TRUE)))
})

test_that("resolve_sample_group works normally once SampleID_ALL exists", {
  ca_dir = withr::local_tempdir()
  writeLines(c("S1\tL1", "S2\tL1", "S3\tL2"),
            file.path(ca_dir, "SampleID_ALL"))
  sample_ids_file = withr::local_tempfile()
  writeLines(c("S1", "S3"), sample_ids_file)
  config = list(filenames = list(all_sample_ids = "SampleID_ALL"))

  result = resolve_sample_group(sample_ids_file, ca_dir, config, "Build MST")
  expect_equal(sort(result$id), c("S1", "S3"))
})
