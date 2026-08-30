# Regression tests for bugs found in the 2026-08-27 review:
# 1. sequential append=TRUE writes went straight to the final path, so a
#    crash mid-write left a partial report there.
# 2. two metadata columns matching /failed/i (or /lineage/i) crashed the
#    write with a "length > 1" error from && / || on a non-scalar match.

make_general_info = function() {
  list(pipeline_version = "1.0", res_catalog = "C", reference = "H37Rv")
}

test_that("io_write_id_report writes atomically, with no leftover temp file, and keeps a backup", {
  td = withr::local_tempdir()
  f = file.path(td, "id_S1.txt")
  metadata = data.frame(ID = "S1", seq_run = "r", taxonomy_species = "MTB",
                        mapping_reads = "", lineage = "L4", Failed_reason = "",
                        stringsAsFactors = FALSE)

  io_write_id_report(metadata = metadata, filename = f, general_info = make_general_info(),
                     resistance = data.frame(x = 1), clusters = "S1")

  expect_true(file.exists(f))
  expect_false(file.exists(paste0(f, ".tmp")))
  expect_true(any(grepl("^id_S1_.*\\.txt$", basename(list.files(td)))))
  expect_true(any(grepl("End of Report", readLines(f))))
})

test_that("io_write_id_report doesn't crash when two columns match /failed/i", {
  td = withr::local_tempdir()
  f = file.path(td, "id_S1.txt")
  metadata = data.frame(ID = "S1", seq_run = "r", taxonomy_species = "MTB",
                        mapping_reads = "", lineage = "L4",
                        seq_failed = "reasonA", mapping_failed = "reasonB",
                        stringsAsFactors = FALSE)

  expect_no_error(
    io_write_id_report(metadata = metadata, filename = f, general_info = make_general_info(),
                       resistance = data.frame(x = 1), clusters = "S1")
  )
  lines = readLines(f)
  expect_true(any(grepl("reasonA", lines)))
  expect_true(any(grepl("reasonB", lines)))
})

test_that("io_write_id_report doesn't crash when two columns match /lineage/i, both empty", {
  td = withr::local_tempdir()
  f = file.path(td, "id_S1.txt")
  metadata = data.frame(ID = "S1", seq_run = "r", taxonomy_species = "MTB",
                        mapping_reads = "", lineage = "", lineage_confidence = "",
                        Failed_reason = "", stringsAsFactors = FALSE)

  expect_no_error(
    io_write_id_report(metadata = metadata, filename = f, general_info = make_general_info(),
                       resistance = data.frame(x = 1), clusters = "S1")
  )
  lines = readLines(f)
  epidemiology_line = which(grepl("Epidemiology", lines))
  expect_equal(lines[epidemiology_line + 1], "Not done")
})
