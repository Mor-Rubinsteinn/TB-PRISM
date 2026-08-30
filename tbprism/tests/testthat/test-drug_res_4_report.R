# Regression test for a critical bug found in the 2026-08-27 review:
# digits=2 was passed to as.numeric() (a no-op there) instead of round(),
# silently truncating every allele frequency in the resistance report to a
# whole number.

test_that("res_4_report rounds Freq to 2 decimal places, not to a whole number", {
  reslist = list(
    RIF = list(
      summary = "Mutation/s conferring resistance",
      mutations = data.frame(
        Gene = "rpoB", Subst = "Ser450Leu", Freq = "0.87",
        stringsAsFactors = FALSE
      )
    )
  )
  resmut_names = c("Gene", "Subst", "Freq")

  result = res_4_report(reslist, report_mode = "all", resmut_names = resmut_names)

  # result's last row is an underscore separator line (add_end_line()),
  # which coerces the whole column to character - the mutation row itself
  # is what the fix affects.
  expect_equal(as.numeric(result$Freq[1]), 0.87)
})
