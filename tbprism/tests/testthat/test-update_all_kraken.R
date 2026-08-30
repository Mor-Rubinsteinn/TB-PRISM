# Regression tests for bugs found in the 2026-08-27 review:
# 1. the "quit" policy called quit("no") directly, killing the R session
#    and bypassing all pipeline logging.
# 2. rbind() doesn't reorder columns to match its first argument when
#    that argument has zero rows, even if the column names match -
#    silently mislabeling data when the "replace" branch's first argument
#    (previous results with every overlapping sample removed) is empty
#    and the new results' columns are in a different order. Fixed with
#    rbind_by_name(), not dplyr::bind_rows() - see #3 below for why.
# 3. dplyr::bind_rows() (the first fix for #2) turned out to be too
#    strict: it errors if the same column has a different type between
#    the two tables, which happened in real use once every current
#    sample was already present in kraken_all_file (0-row filtered
#    new_kraken, whose column types no longer matched all_kraken's).
#    rbind() itself coerces the type mismatch instead of erroring.

test_that("update_all_kraken 'quit' policy raises a normal, catchable error", {
  kraken_compare = list(S1 = list(diff_table = data.frame(x = 1)))
  new_kraken = data.frame(SampleID = "S1", A = 1)
  all_kraken = data.frame(SampleID = "S1", A = 2)

  expect_error(
    update_all_kraken(new_kraken, all_kraken, kraken_compare, update_policy = "quit"),
    class = "simpleError"
  )
})

test_that("update_all_kraken 'replace' preserves column identity when columns are reordered and the overlap is total", {
  all_kraken = data.frame(SampleID = c("S1", "S2"), C = c("x", "y"), B = c(1, 2),
                          stringsAsFactors = FALSE)
  new_kraken = data.frame(SampleID = c("S1", "S2"), B = c(9, 9), C = c("z", "w"),
                          stringsAsFactors = FALSE)
  kraken_compare = list(S1 = list(diff_table = data.frame(x = 1)),
                        S2 = list(diff_table = data.frame(x = 1)))

  result = update_all_kraken(new_kraken, all_kraken, kraken_compare, update_policy = "replace")

  expect_equal(names(result), c("SampleID", "C", "B"))
  expect_equal(result$C[result$SampleID == "S1"], "z")
  expect_equal(result$B[result$SampleID == "S1"], 9)
})

test_that("update_all_kraken doesn't crash when a column's type differs and nothing new is added", {
  # Every sample in new_kraken is already in all_kraken with identical
  # results (ndiff == 0 for all of them), so new_kraken gets filtered down
  # to 0 rows before combining - and its "percent" column happens to be
  # numeric where all_kraken's is character (a real, observed difference
  # in inferred column type between reads of kraken2 output).
  all_kraken = data.frame(SampleID = "S1", percent = "95.2",
                          stringsAsFactors = FALSE, check.names = FALSE)
  new_kraken = data.frame(SampleID = "S1", percent = 95.2,
                          stringsAsFactors = FALSE, check.names = FALSE)
  kraken_compare = list(S1 = list(diff_table = data.frame()[0, ]))

  expect_no_error(
    result <- update_all_kraken(new_kraken, all_kraken, kraken_compare, update_policy = "ask_user")
  )
  expect_equal(nrow(result), 1)
})
