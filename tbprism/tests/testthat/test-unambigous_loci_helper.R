# Regression tests for two bugs found (one while fixing the other) in the
# 2026-08-27 review:
# 1. add_ins() errored with a mixed positive/negative subscript on a
#    0-row position table (1:(nrow(pt)-1) becomes 1:-1), reachable for a
#    genuinely poor-quality sample with every position filtered out.
# 2. while fixing that, assigning a bare 0 to a new column of a 0-row
#    data.frame turned out to itself error ("replacement has 1 row, data
#    has 0") - masked until the first bug's early return was added.

make_pt = function(nrow) {
  cols = c("Insindex", "As", "Cs", "Gs", "Ts", "Ns", "GAPs",
          "as", "cs", "gs", "ts", "ns", "gaps",
          "Aqual_20", "Cqual_20", "G_qual_20", "Tqual_20", "Nqual_20", "GAPqual_20")
  if (nrow == 0)
    return(as.data.frame(setNames(replicate(length(cols), integer(0), simplify = FALSE), cols)))
  as.data.frame(matrix(0, nrow = nrow, ncol = length(cols), dimnames = list(NULL, cols)))
}

test_that("add_ins handles a 0-row position table without error", {
  pt = make_pt(0)

  result = add_ins(pt)

  expect_equal(nrow(result), 0)
  expect_true(all(c("INS", "ins", "INSqual_20") %in% names(result)))
})

test_that("add_ins still integrates an insertion row into the base row's INS column", {
  pt = make_pt(2)
  pt$Insindex = c(0, 1)
  pt[2, c("As", "Cs", "Gs", "Ts", "Ns", "GAPs")] = c(5, 0, 0, 0, 0, 0)

  result = add_ins(pt)

  expect_equal(nrow(result), 1)
  expect_equal(result$INS, 5)
})
