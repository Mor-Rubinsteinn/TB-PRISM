# Regression test for a crash found in a real single-sample run (2026-10-08,
# Oxfordshire_2014, sample ERR400306): cluster detection aborted with
# "arguments imply differing number of rows: 0, 1". The sample had clustered
# with older samples, so no new sample was left ungrouped, and
# data.frame(id = <empty>, group = "ungrouped") is an error in R (a length-1
# column can't be recycled against a zero-length one). The old code only
# worked when at least one new sample happened to be ungrouped.

df = function(id, group) data.frame(id = id, group = group, stringsAsFactors = FALSE)

test_that("no error, and no change, when every new sample is already in a group", {
  group = df(c("ERR400306", "ERR400310"), c("group_14", "group_14"))

  res = add_ungrouped_ids(group, new_ids = "ERR400306")

  expect_equal(res, group)
})

test_that("new samples that are in no group get an ungrouped row", {
  group = df(c("A", "B"), c("group_1", "group_1"))

  res = add_ungrouped_ids(group, new_ids = c("A", "C", "D"))

  expect_equal(res$id, c("A", "B", "C", "D"))
  expect_equal(res$group, c("group_1", "group_1", "ungrouped", "ungrouped"))
})

test_that("a single new sample with no groups at all comes out ungrouped", {
  res = add_ungrouped_ids(df(character(), character()), new_ids = "A")

  expect_equal(res$id, "A")
  expect_equal(res$group, "ungrouped")
})

test_that("old samples already in the group table are not touched or re-added", {
  group = df(c("OLD", "NEW1"), c("group_2", "group_2"))

  res = add_ungrouped_ids(group, new_ids = c("NEW1", "NEW2"))

  expect_equal(sum(res$id == "OLD"), 1)
  expect_equal(sum(res$id == "NEW1"), 1)
  expect_equal(res$group[res$id == "NEW2"], "ungrouped")
})
