test_that("get_n_cores handles default, available, and numeric-string modes", {
  expect_null(get_n_cores("default"))
  expect_null(get_n_cores(character(0)))
  expect_equal(get_n_cores("4"), 4L)
  expect_gt(get_n_cores("available"), 0)
})

test_that("get_n_cores errors clearly on an unrecognized value", {
  expect_error(get_n_cores("aviable"), "Invalid value for number of cores")
})
