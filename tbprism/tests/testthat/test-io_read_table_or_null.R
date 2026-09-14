# Regression test for a real crash found running the pipeline in a Docker
# container on 2026-09-14: step_read_taxonomy() used io_read_table() to
# read Taxa_summary_all.tsv, a global cross-run summary file that doesn't
# exist yet on a fresh install - it crashed with a low-level "cannot open
# the connection" error instead of treating "no previous results" as the
# normal first-run case (as compare_kraken_results()/update_all_kraken()
# already do for a NULL all_kraken).

test_that("io_read_table_or_null returns NULL when the file doesn't exist", {
  nonexistent = file.path(withr::local_tempdir(), "Taxa_summary_all.tsv")
  expect_null(io_read_table_or_null(nonexistent))
})

test_that("io_read_table_or_null reads the file normally when it exists", {
  f = withr::local_tempfile(fileext = ".tsv")
  io_write_tsv(data.frame(SampleID = "S1", pct = 42), filename = f)
  df = io_read_table_or_null(f)
  expect_equal(df$SampleID, "S1")
  expect_equal(df$pct, 42)
})
