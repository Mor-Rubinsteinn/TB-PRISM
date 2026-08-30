test_that("already_in_ca_decide falls back to 'replace' for ask_user in a non-interactive session", {
  log = local_log_capture()
  # a second column avoids R's single-column data.frame row-subsetting
  # drop-to-vector behavior
  metadata = data.frame(ID = c("S1", "S2"), LibNumber = c("L1", "L1"),
                        stringsAsFactors = FALSE)
  prev_dir = list(S1 = "/old/dir")

  result = already_in_ca_decide(metadata, prev_dir, already_in_ca = "ask_user")

  # "replace" keeps every sample (both S1 and S2 proceed, overwriting any
  # previous comparative-analysis results for S1)
  expect_equal(sort(result$ID), c("S1", "S2"))
  expect_true(any(grepl("not interactive", log())))
})

test_that("already_in_ca_decide 'skip' excludes samples already present", {
  # a second column avoids R's single-column data.frame row-subsetting
  # drop-to-vector behavior
  metadata = data.frame(ID = c("S1", "S2"), LibNumber = c("L1", "L1"),
                        stringsAsFactors = FALSE)
  prev_dir = list(S1 = "/old/dir")

  result = already_in_ca_decide(metadata, prev_dir, already_in_ca = "skip")

  expect_equal(result$ID, "S2")
})
