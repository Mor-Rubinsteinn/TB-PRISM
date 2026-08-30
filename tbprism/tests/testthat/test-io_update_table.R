# Regression test for a critical bug found in the 2026-08-27 review:
# backup pruning scanned every file in the shared directory against the
# size cap, not just backups of the table actually being updated - so an
# unrelated file sitting in the same directory could get deleted.

test_that("io_update_table's backup pruning never touches an unrelated file in the same directory", {
  td = withr::local_tempdir()
  important_file = file.path(td, "important_unrelated_results.tsv")
  writeLines(strrep("x", 50), important_file)

  tablefile = file.path(td, "tracked_table.tsv")
  for (i in 1:5) {
    Sys.sleep(1.1)
    io_update_table(df = data.frame(x = rep(i, 50)), filename = tablefile,
                    max_backups = list(dir_size = 200))
  }

  expect_true(file.exists(important_file))
  # old backups of the tracked table were still pruned, just not the
  # unrelated file
  expect_lt(sum(grepl("^tracked_table_", basename(list.files(td)))), 5)
})

test_that("io_update_table writes the current data and a dated backup", {
  td = withr::local_tempdir()
  tablefile = file.path(td, "table.tsv")

  io_update_table(df = data.frame(x = 1:2), filename = tablefile)

  expect_equal(read.delim(tablefile)$x, 1:2)
  expect_true(any(grepl("^table_.*\\.tsv$", basename(list.files(td)))))
})
