# A run's own Clusters/groups.tab (which the sample reports read) used to
# number its clusters from group_1 on, independent of the master all-runs
# table, so the same cluster had two different names - in real
# Oxfordshire_2014 data a run's "group_1" was the master's "group_4", and
# so on for almost every run. The run's table is now relabelled from the
# master (which keeps its names stable as it grows). Only names change.

df = function(id, group) data.frame(id = id, group = group, stringsAsFactors = FALSE)

test_that("a run's cluster takes the master's name for it", {
  group  = df(c("ERR400306", "ERR400369", "ERR400400"), "group_1")   # the run's own numbering
  master = df(c("ERR400306", "ERR400369", "ERR400400", "X", "Y"),
              c("group_4", "group_4", "group_4", "group_1", "group_1"))

  res = use_master_group_names(group, master)

  expect_equal(res$group, rep("group_4", 3))
  expect_equal(res$id, group$id)
})

test_that("run clusters that are numbered in the opposite order come out in the master's order and names", {
  # as in a real run: the run's group_1 is the master's group_3, its group_2 is the master's group_1
  group  = df(c("A", "B", "C", "D", "E"), c("group_1", "group_1", "group_2", "group_2", "group_2"))
  master = df(c("A", "B", "C", "D", "E"), c("group_3", "group_3", "group_1", "group_1", "group_1"))

  res = use_master_group_names(group, master)

  expect_equal(res$id, c("C", "D", "E", "A", "B"))
  expect_equal(res$group, c("group_1", "group_1", "group_1", "group_3", "group_3"))
})

test_that("ungrouped samples stay ungrouped and are listed last; membership is unchanged", {
  group  = df(c("A", "B", "U1", "U2"), c("group_1", "group_1", "ungrouped", "ungrouped"))
  master = df(c("A", "B", "U1", "U2", "OLD"), c("group_7", "group_7", "ungrouped", "ungrouped", "group_7"))

  res = use_master_group_names(group, master)

  expect_equal(res$id, c("A", "B", "U1", "U2"))
  expect_equal(res$group, c("group_7", "group_7", "ungrouped", "ungrouped"))
})

test_that("an empty table comes back empty without error", {
  res = use_master_group_names(df(character(), character()), df("A", "ungrouped"))
  expect_equal(nrow(res), 0)
})

# --- the two steps together, as step_find_clusters() runs them ---------------

run_both = function(master_before, run_group) {
  master_after = merge_cluster_tables(master_before, run_group)
  list(master = master_after, run = use_master_group_names(run_group, master_after))
}

test_that("a brand-new cluster gets the next free master number; the run file shows it", {
  master_before = df(c("A", "B", "C", "D", "E"),
                     c("group_1", "group_1", "group_2", "group_2", "ungrouped"))
  run_group = df(c("G", "H", "I"), c("group_1", "group_1", "ungrouped"))   # the run's own group_1

  res = run_both(master_before, run_group)

  expect_equal(res$run$group[res$run$id %in% c("G", "H")], c("group_3", "group_3"))
  expect_equal(res$master$group[res$master$id == "G"], "group_3")
  expect_equal(res$run$group[res$run$id == "I"], "ungrouped")
})

test_that("a new sample joining an existing master cluster shows that cluster's name, not the run's", {
  master_before = df(c("A", "B", "C", "D"), c("group_1", "group_1", "group_2", "group_2"))
  run_group = df(c("D", "NEW"), c("group_1", "group_1"))   # run's group_1 = master's group_2

  res = run_both(master_before, run_group)

  expect_equal(res$run$group, c("group_2", "group_2"))
  expect_equal(res$master$group[res$master$id == "NEW"], "group_2")
})

test_that("when a run joins two master clusters, the run file shows the surviving (lowest) name", {
  master_before = df(c("A", "B", "C", "D"), c("group_1", "group_1", "group_2", "group_2"))
  run_group = df(c("B", "C", "NEW"), rep("group_1", 3))    # bridges master group_1 and group_2

  res = run_both(master_before, run_group)

  expect_true(all(res$run$group == "group_1"))
  expect_false("group_2" %in% res$master$group)      # the higher name is gone from the master
  expect_equal(res$master$group[res$master$id == "D"], "group_1")
})

test_that("an old ungrouped sample that joins a group shows the group name in the run file", {
  master_before = df(c("A", "B", "OLD"), c("group_1", "group_1", "ungrouped"))
  run_group = df(c("OLD", "NEW"), c("group_1", "group_1"))

  res = run_both(master_before, run_group)

  expect_equal(res$run$group, c("group_2", "group_2"))
  expect_false(any(duplicated(res$master$id)))
})
