# Regression tests for the underlying helper behind two "same footgun,
# different fix" bugs found in the 2026-08-27 review, in update_all_kraken()
# and step_resistance_substeps.R's local mutation-catalog update:
#
# 1. rbind() silently takes the second argument's column order (not the
#    first's) whenever the first argument has zero rows, even when both
#    have exactly the same column names.
# 2. dplyr::bind_rows() - the first fix for #1 - turned out to be too
#    strict about column type: it errors if the same column is (say)
#    character in one table and numeric in the other, which real
#    kraken2/MTBseq output can do across runs. rbind() itself just
#    coerces the type mismatch instead of erroring.

test_that("rbind_by_name reorders the second table's columns to match the first's", {
  x = data.frame(A = character(), B = character(), C = character(), stringsAsFactors = FALSE)
  y = data.frame(C = "c1", A = "a1", B = "b1", stringsAsFactors = FALSE)

  result = rbind_by_name(x, y)

  expect_equal(names(result), c("A", "B", "C"))
  expect_equal(result$A, "a1")
  expect_equal(result$C, "c1")
})

test_that("rbind_by_name doesn't crash on a type mismatch that dplyr::bind_rows() would reject", {
  x = data.frame(SampleID = "S1", percent = "95.2", stringsAsFactors = FALSE)
  y = data.frame(SampleID = character(0), percent = numeric(0))

  expect_error(dplyr::bind_rows(x, y))
  expect_no_error(result <- rbind_by_name(x, y))
  expect_equal(nrow(result), 1)
})

test_that("rbind_by_name errors clearly on a genuine column mismatch, naming the columns", {
  x = data.frame(A = "1", B = "2", stringsAsFactors = FALSE)
  y = data.frame(A = "3", C = "4", stringsAsFactors = FALSE)

  expect_error(rbind_by_name(x, y), "different columns")
})
