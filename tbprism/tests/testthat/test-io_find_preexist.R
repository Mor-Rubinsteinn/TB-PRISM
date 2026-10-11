# Regression test for a real failure (2026-10-11, demo run): cluster detection
# aborted with "...240-19_S6.gatk_position_table.tab ...445-19_S9.gatk_position_table.tab
# match more than one ID". Sample IDs were used as unanchored regexes against
# the file names, so samples 40-19_S6 and 45-19_S9 also claimed the files of
# samples 240-19_S6 and 445-19_S9 (both are in the master comparative analysis).

make_files = function(dir, names) file.create(file.path(dir, names))

test_that("an ID that is the tail of another ID does not claim that sample's file", {
  d = withr::local_tempdir()
  make_files(d, c("40-19_S6.gatk_position_table.tab", "240-19_S6.gatk_position_table.tab",
                  "45-19_S9.gatk_position_table.tab", "445-19_S9.gatk_position_table.tab"))
  ids = c("40-19_S6", "240-19_S6", "45-19_S9", "445-19_S9")

  res = io_find_preexist(d, ids, "gatk_position_table.tab", step_name = "t")

  expect_equal(lapply(res, basename),
               list(`40-19_S6` = "40-19_S6.gatk_position_table.tab",
                    `240-19_S6` = "240-19_S6.gatk_position_table.tab",
                    `45-19_S9` = "45-19_S9.gatk_position_table.tab",
                    `445-19_S9` = "445-19_S9.gatk_position_table.tab"))
})

test_that("an ID that is the head of another ID does not claim it either", {
  d = withr::local_tempdir()
  make_files(d, c("ERR1_report.tsv", "ERR10_report.tsv", "ERR1-b_report.tsv", "ERR1_S2_1P.fq.gz"))

  res = io_find_preexist(d, c("ERR1", "ERR10", "ERR1-b"), "_report.tsv$|_1P.fq.gz$", step_name = "t")

  expect_setequal(basename(res$ERR1), c("ERR1_report.tsv", "ERR1_S2_1P.fq.gz"))
  expect_equal(basename(res$ERR10), "ERR10_report.tsv")
  expect_equal(basename(res$`ERR1-b`), "ERR1-b_report.tsv")
})

test_that("IDs with regex metacharacters are matched literally", {
  d = withr::local_tempdir()
  make_files(d, c("A.B_S1_R1.fq.gz", "AxB_S1_R1.fq.gz"))

  res = io_find_preexist(d, "A.B_S1", "_R1.fq.gz$", step_name = "t")

  expect_equal(basename(res[[1]]), "A.B_S1_R1.fq.gz")
})

test_that("an ID with no file gets an empty entry; two IDs for one file still abort", {
  d = withr::local_tempdir()
  make_files(d, "X_S1.tab")

  res = io_find_preexist(d, c("X_S1", "Y_S2"), "tab$", step_name = "t")
  expect_length(res$Y_S2, 0)

  expect_equal(io_check_preexist(d, c("X_S1", "Y_S2"), "tab$", step_name = "t"), "X_S1")
})
