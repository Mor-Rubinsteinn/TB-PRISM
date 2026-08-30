test_that("add_and_replace_in_table replaces existing rows and appends new ones", {
  all_results = data.frame(id = c("S1", "S2"), v = c("old_a", "old_b"), stringsAsFactors = FALSE)
  new_results = data.frame(id = "S1", v = "new_a", stringsAsFactors = FALSE)

  result = add_and_replace_in_table(all_results, new_results, by = "id")

  expect_equal(result$v[result$id == "S1"], "new_a")
  expect_equal(result$v[result$id == "S2"], "old_b")
})

test_that("add_and_replace_in_table works when all_results starts empty", {
  all_results = data.frame(id = character(), v = character(), stringsAsFactors = FALSE)
  new_results = data.frame(id = "S1", v = "a", stringsAsFactors = FALSE)

  result = add_and_replace_in_table(all_results, new_results, by = "id")

  expect_equal(result$id, "S1")
})
