test_that("io_bundled_data_path resolves to a real, existing bundled file by default", {
  # Not asserting the path literally contains "extdata": under
  # devtools::load_all() (as this test runs under), tbprism/inst/extdata/*
  # are symlinks that resolve straight through to reference_data/ at the
  # repo root - only a real install (see the installed-package check this
  # was verified against manually) copies real files under an "extdata"
  # directory. What actually matters is that a real file is found.
  path = io_bundled_data_path("M._tuberculosis_H37Rv_2015-11-13.fasta")
  expect_true(file.exists(path))
  expect_gt(file.size(path), 0)
})

test_that("io_bundled_data_path honors TB_PRISM_REFERENCE_DATA when set", {
  custom_dir = withr::local_tempdir()
  withr::local_envvar(TB_PRISM_REFERENCE_DATA = custom_dir)
  expect_equal(io_bundled_data_path("some_file.tab"), file.path(custom_dir, "some_file.tab"))
})
