# Regression tests for two bugs found in the 2026-08-27 review:
# 1. the mutation catalog version was hardcoded instead of read from
#    config, so it went stale the moment the real catalog was updated.
# 2. the report was written directly to its final path across many
#    sequential writes, so a crash mid-write left a partial report there.

test_that("io_write_res_report writes the passed-in catalog version, not a hardcoded one", {
  td = withr::local_tempdir()
  f = file.path(td, "res_S1.txt")

  # suppressWarnings(): pipeline_dir defaults to "unknown" here, which
  # run_info()/git_tag() harmlessly (if noisily) fail to find a git repo
  # for - unrelated to what this test checks
  suppressWarnings(io_write_res_report(
    resistance = list(RIF = list(summary = "No mutation", mutations = NULL)),
    resistancefile = f, samplename = "S1", druglist = list(RIF = "Rifampicin"),
    res_catalog = "WHO-UCN-TB-2099.1-TEST"
  ))

  lines = readLines(f)
  expect_true(any(grepl("WHO-UCN-TB-2099.1-TEST", lines)))
})

test_that("io_write_res_report writes atomically, with no leftover temp file, and keeps a backup", {
  td = withr::local_tempdir()
  f = file.path(td, "res_S1.txt")

  suppressWarnings(io_write_res_report(
    resistance = list(RIF = list(summary = "No mutation", mutations = NULL)),
    resistancefile = f, samplename = "S1", druglist = list(RIF = "Rifampicin"),
    res_catalog = "C"
  ))

  expect_true(file.exists(f))
  expect_false(file.exists(paste0(f, ".tmp")))
  expect_true(any(grepl("^res_S1_.*\\.txt$", basename(list.files(td)))))
})
