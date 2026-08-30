# Regression tests for a bug found in the 2026-08-27 pipeline review:
# check_NA() crashed with "dim(X) must have a positive length" whenever a
# drug had zero mutations on either side, which was the common case.

test_that("compare_resistance_report doesn't crash when a drug has no mutations on either side", {
  old_res = list(EMB = list(mutations = NULL,
                            summary = "No resistance associated mutation was found"))
  new_res = list(EMB = list(mutations = NULL,
                            summary = "No Mutation was found"))

  expect_no_error(result <- compare_resistance_report(old_res, new_res))
  expect_true(any(grepl("No Mutation was found", result)))
})

test_that("compare_resistance_report doesn't crash when only one side has zero mutations", {
  old_res = list(EMB = list(mutations = data.frame(Gene = character(), Subst = character()),
                            summary = "x"))
  new_res = list(EMB = list(mutations = NULL, summary = "y"))

  expect_no_error(compare_resistance_report(old_res, new_res))
})

test_that("compare_resistance_report still detects a real NA-vs-value difference", {
  mut_old = data.frame(Gene = "rpoB", Subst = "Ser450Leu", Freq = NA, stringsAsFactors = FALSE)
  mut_new = data.frame(Gene = "rpoB", Subst = "Ser450Leu", Freq = 0.9, stringsAsFactors = FALSE)

  result = check_NA(drug = "RIF", new_drugmut = mut_new, old_drugmut = mut_old)

  expect_true(any(grepl("Freq", result)))
})

test_that("compare_summary handles both-NA, one-NA, equal, and differing summaries", {
  expect_null(compare_summary(list(summary = NA), list(summary = NA)))
  expect_match(compare_summary(list(summary = NA), list(summary = "x")), "old results: x")
  expect_null(compare_summary(list(summary = "a"), list(summary = "a")))
  expect_match(compare_summary(list(summary = "a"), list(summary = "b")), "New results: a")
})
