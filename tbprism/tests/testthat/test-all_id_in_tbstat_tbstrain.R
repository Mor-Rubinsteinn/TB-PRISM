# Regression test for a real bug: all_id_in_tbstat_tbstrain() only checked
# for a MISSING sample row (length == 0), not a duplicate one (length > 1).
# TBstats/TBstrains each write a single file shared across every sample
# processed in mtbseq_dir, appended into rather than regenerated each run -
# a duplicate row for an already-present sample used to be silently
# treated as "step already complete" (leaving the corrupted file in place
# forever), instead of correctly triggering a rerun (see step_MTBseq.R,
# which now also deletes the stale file first so MTBseq writes a clean one).

test_that("all_id_in_tbstat_tbstrain returns FALSE when a sample has a duplicate row", {
  f = withr::local_tempfile()
  writeLines(c("SampleID\tLibraryID\tOther", "S1\tL1\tx", "S1\tL1\ty"), f)
  metadata = data.frame(ID = "S1", LibNumber = "L1")
  expect_false(all_id_in_tbstat_tbstrain(f, metadata))
})

test_that("all_id_in_tbstat_tbstrain returns FALSE when a sample is missing", {
  f = withr::local_tempfile()
  writeLines(c("SampleID\tLibraryID\tOther", "S2\tL1\tx"), f)
  metadata = data.frame(ID = "S1", LibNumber = "L1")
  expect_false(all_id_in_tbstat_tbstrain(f, metadata))
})

test_that("all_id_in_tbstat_tbstrain returns TRUE when every sample has exactly one clean row", {
  f = withr::local_tempfile()
  writeLines(c("SampleID\tLibraryID\tOther", "S1\tL1\tx", "S2\tL1\ty"), f)
  metadata = data.frame(ID = c("S1", "S2"), LibNumber = c("L1", "L1"))
  expect_true(all_id_in_tbstat_tbstrain(f, metadata))
})
