test_that("io_remove_symlinks deletes a real symlink", {
  td = withr::local_tempdir()
  target = file.path(td, "target.txt")
  writeLines("data", target)
  link = file.path(td, "link.txt")
  file.symlink(target, link)

  io_remove_symlinks(link, step_name = "test")

  expect_false(file.exists(link))
  expect_true(file.exists(target))
})

test_that("io_remove_symlinks refuses to delete a real file and leaves it in place", {
  td = withr::local_tempdir()
  real_file = file.path(td, "real.txt")
  writeLines("not a symlink", real_file)

  expect_error(io_remove_symlinks(real_file, step_name = "test"))
  expect_true(file.exists(real_file))
})

test_that("io_remove_symlinks silently ignores a path that doesn't exist", {
  expect_no_error(io_remove_symlinks(file.path(withr::local_tempdir(), "missing.txt")))
})
