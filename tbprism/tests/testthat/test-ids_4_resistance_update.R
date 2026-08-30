# Regression tests for two bugs found in the 2026-08-27 review:
# 1. the "quit" policy called quit("no") directly (the same class of bug
#    as update_all_kraken.R's), killing the R session outright.
# 2. logger::log_info(msg, "\n\n") passed msg unguarded, which would
#    crash if msg were ever a multi-line/vector message (it currently
#    always happens to be scalar at its one call site).

test_that("ids_4_resistance_update 'quit' policy raises a normal, catchable error", {
  expect_error(
    ids_4_resistance_update(ids = "S1", msg = "differs", difflist = list(S1 = "diff"),
                            update_policy = "quit"),
    class = "simpleError"
  )
})

test_that("ids_4_resistance_update handles a multi-line msg without crashing the logger", {
  expect_no_error(
    ids_4_resistance_update(ids = "S1", msg = c("line1", "line2"),
                            difflist = list(S1 = "diff"), update_policy = "skip")
  )
})

test_that("ids_4_resistance_update 'skip' removes ids with differences", {
  result = ids_4_resistance_update(ids = c("S1", "S2"), msg = "differs",
                                   difflist = list(S1 = "diff"), update_policy = "skip")

  expect_equal(result, "S2")
})
