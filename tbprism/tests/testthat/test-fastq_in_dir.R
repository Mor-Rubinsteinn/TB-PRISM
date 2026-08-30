# Regression test for a bug found in the 2026-08-27 review: a redundant
# top-level list.files() scan was computed and discarded on every call
# (list.dirs() already includes the root directory, so it was dead code,
# not a functional gap - this just confirms top-level files are still found).

test_that("fastqfiles_in_dir finds both top-level and nested fastq files", {
  td = withr::local_tempdir()
  dir.create(file.path(td, "sub"))
  writeLines("x", file.path(td, "a_R1.fq.gz"))
  writeLines("x", file.path(td, "sub", "b_R1.fq.gz"))

  result = fastqfiles_in_dir(td, "\\.fq\\.gz$")

  expect_equal(sort(basename(result)), c("a_R1.fq.gz", "b_R1.fq.gz"))
})

test_that("fastqfiles_in_dir errors when no fastq files are found", {
  td = withr::local_tempdir()

  expect_error(fastqfiles_in_dir(td, "\\.fq\\.gz$"), "No FASTQ files found")
})
