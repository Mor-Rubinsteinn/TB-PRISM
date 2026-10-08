# Regression test for a bug found in real data (2026-10-08, Oxfordshire_2014
# validation run): the master all-runs groups.tab listed 9 samples twice,
# once in a group and once as "ungrouped". A sample that was ungrouped when
# an earlier batch was added joined a group once a later batch brought in a
# close relative, but its old "ungrouped" row was never removed - the
# merge unioned the old and new ungrouped rows without checking whether the
# id had since been grouped. (The per-batch groups.tab files were fine;
# only the cross-run master table accumulated the stale rows.)

df = function(id, group) data.frame(id = id, group = group, stringsAsFactors = FALSE)

test_that("an old ungrouped sample that joins a group is listed once, as grouped", {
  cluster_all = df(c("A", "B"), "ungrouped")
  group = df(c("A", "C", "D"), c("group_1", "group_1", "ungrouped"))

  res = merge_cluster_tables(cluster_all, group)

  expect_equal(sum(res$id == "A"), 1)
  expect_equal(res$group[res$id == "A"], "group_1")
  expect_equal(res$group[res$id == "C"], "group_1")
  expect_equal(res$group[res$id == "B"], "ungrouped")
  expect_equal(res$group[res$id == "D"], "ungrouped")
  expect_false(any(duplicated(res$id)))
})

test_that("samples that stay ungrouped are kept, once", {
  cluster_all = df(c("A", "B"), "ungrouped")
  group = df(c("C", "B"), "ungrouped")   # B re-appears ungrouped in a later run

  res = merge_cluster_tables(cluster_all, group)

  expect_setequal(res$id, c("A", "B", "C"))
  expect_true(all(res$group == "ungrouped"))
  expect_false(any(duplicated(res$id)))
})

test_that("works on the very first run, when the master table is still empty", {
  cluster_all = df(character(), character())
  group = df(c("A", "B", "C"), c("group_1", "group_1", "ungrouped"))

  res = merge_cluster_tables(cluster_all, group)

  expect_setequal(res$id, c("A", "B", "C"))
  expect_equal(res$group[res$id == "C"], "ungrouped")
  expect_equal(length(unique(res$group[res$id %in% c("A", "B")])), 1)
})

test_that("groups from different runs that share a sample are merged, with no stale ungrouped rows", {
  cluster_all = df(c("X", "Y", "U"), c("group_1", "group_1", "ungrouped"))
  group = df(c("Y", "Z", "U"), c("group_1", "group_1", "group_1"))  # U now joins too

  res = merge_cluster_tables(cluster_all, group)

  expect_setequal(res$id, c("X", "Y", "Z", "U"))
  expect_false(any(duplicated(res$id)))
  expect_false("ungrouped" %in% res$group)
  expect_equal(length(unique(res$group)), 1)
})
