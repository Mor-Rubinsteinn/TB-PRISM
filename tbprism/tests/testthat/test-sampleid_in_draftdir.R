# Regression test for a bug found in the 2026-08-27 review: the
# missing-file warning only fired when 2+ samples were missing files in a
# draft directory - a single missing sample was silently dropped with no
# warning at all, and an ambiguously-matched sample (matching more than
# one file) was never warned about regardless of count.

test_that("sampleid_in_draftdir warns about a single missing sample and an ambiguous match", {
  td = withr::local_tempdir()
  d = file.path(td, "postab")
  dir.create(d)
  # S1: has exactly one matching file (good). S2: no matching file
  # (missing). S3: matches two files (ambiguous).
  writeLines("x", file.path(d, "S1_L1_postab.tsv"))
  writeLines("x", file.path(d, "S3_L1_postab_v1.tsv"))
  writeLines("x", file.path(d, "S3_L1_postab_v2.tsv"))

  sample_id = data.frame(id = c("S1", "S2", "S3"), lib = c("L1", "L1", "L1"),
                         stringsAsFactors = FALSE)
  input_steps = data.frame(dir = "postab", file_pattern = "<sampleid>_<lib>_postab.*\\.tsv",
                           stringsAsFactors = FALSE)

  log = local_log_capture()
  result = sampleid_in_draftdir(sample_id, draftdir = td, input_steps = input_steps)

  expect_equal(result$id, "S1")
  expect_true(any(grepl("do not have all the needed files", log())))
  expect_true(any(grepl("matched more than one file", log())))
  expect_true(any(grepl("S2_L1", log())))
  expect_true(any(grepl("S3_L1", log())))
})
