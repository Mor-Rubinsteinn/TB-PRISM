# Regression test for a bug found in the 2026-08-27 review: with
# overwrite = TRUE, every matching destination was deleted upfront before
# any copying began, so a failure partway through a batch left every
# not-yet-processed destination missing (old content gone, new content
# never written) instead of just the one that actually failed.

test_that("a mid-batch copy failure leaves untouched destinations with their old content intact", {
  src = withr::local_tempdir()
  writeLines("new1", file.path(src, "f1.txt"))
  # f2.txt intentionally missing from src, so its copy fails
  writeLines("new3", file.path(src, "f3.txt"))

  dest = withr::local_tempdir()
  writeLines("OLD1", file.path(dest, "f1.txt"))
  writeLines("OLD2", file.path(dest, "f2.txt"))
  writeLines("OLD3", file.path(dest, "f3.txt"))

  expect_error(
    io_import_files(
      input_files = file.path(src, c("f1.txt", "f2.txt", "f3.txt")),
      destination_dir = dest,
      destination_filenames = c("f1.txt", "f2.txt", "f3.txt"),
      mode = "copy"
    ),
    "File copy failed"
  )

  expect_equal(readLines(file.path(dest, "f1.txt")), "new1")
  expect_equal(readLines(file.path(dest, "f3.txt")), "OLD3")
})

test_that("io_import_files copy mode succeeds normally when nothing fails", {
  src = withr::local_tempdir()
  writeLines("a", file.path(src, "f.txt"))
  dest = withr::local_tempdir()

  io_import_files(input_files = file.path(src, "f.txt"), destination_dir = dest,
                  destination_filenames = "f.txt", mode = "copy")

  expect_equal(readLines(file.path(dest, "f.txt")), "a")
})
