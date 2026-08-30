test_that("remove_redundancy keeps one representative per 0-SNP-identical group", {
  group = data.frame(id = c("S1", "S2", "S3", "S4"),
                     group = c("g1", "g1", "g1", "g2"),
                     stringsAsFactors = FALSE)
  ids = c("S1", "S2", "S3", "S4")

  result = remove_redundancy(ids, group)

  # exactly one representative survives from the 3-way g1 cluster, plus
  # the lone g2 sample
  expect_length(result, 2)
  expect_true("S4" %in% result)
  expect_equal(sum(c("S1", "S2", "S3") %in% result), 1)
})

test_that("remove_redundancy is deterministic across repeated calls", {
  group = data.frame(id = c("S3", "S1", "S2"),
                     group = c("g1", "g1", "g1"),
                     stringsAsFactors = FALSE)
  ids = c("S1", "S2", "S3")

  results = replicate(10, remove_redundancy(ids, group), simplify = FALSE)

  expect_true(all(sapply(results[-1], identical, results[[1]])))
})

test_that("remove_redundancy leaves ids alone when nothing overlaps group", {
  group = data.frame(id = character(), group = character(), stringsAsFactors = FALSE)
  ids = c("S1", "S2")

  expect_equal(remove_redundancy(ids, group), ids)
})
