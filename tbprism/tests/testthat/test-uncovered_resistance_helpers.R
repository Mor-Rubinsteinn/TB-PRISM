# Regression test for a bug found in the 2026-08-27 review: an uncovered
# position range that doesn't fall entirely within a single resistance
# region used to crash with "missing value where TRUE/FALSE needed"
# instead of naming the problem.

test_that("get_uncovered_gene_pos errors clearly when a range spans more than one region", {
  res_region = data.frame(From = c(100, 200), To = c(150, 250), Frame = c(1, 1),
                          GeneName = c("geneA", "geneB"), stringsAsFactors = FALSE)
  a = data.frame(POS = "140 to 210", stringsAsFactors = FALSE)

  expect_error(get_uncovered_gene_pos(a, res_region), "do not fall entirely within")
})

test_that("get_uncovered_gene_pos still works normally within a single region", {
  res_region = data.frame(From = c(100, 200), To = c(150, 250), Frame = c(1, 1),
                          GeneName = c("geneA", "geneB"), stringsAsFactors = FALSE)
  a = data.frame(POS = "110 to 120", stringsAsFactors = FALSE)

  result = get_uncovered_gene_pos(a, res_region)

  expect_equal(result, "11 to 21")
})
