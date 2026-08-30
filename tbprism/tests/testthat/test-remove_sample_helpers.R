test_that("count_rows_to_remove counts matching rows", {
  td = withr::local_tempdir()
  f = file.path(td, "table.tsv")
  writeLines(c("ID\tval", "S1\ta", "S2\tb", "S3\tc"), f)

  expect_equal(count_rows_to_remove(f, ids = c("S1", "S3"), id_column = "ID"), 2)
})

test_that("count_rows_to_remove returns 0 for a file that doesn't exist", {
  expect_equal(count_rows_to_remove(file.path(withr::local_tempdir(), "missing.tsv"),
                                    ids = "S1"), 0L)
})
