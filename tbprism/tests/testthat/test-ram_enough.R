# Regression tests for a real bug found running the pipeline in a Docker
# container on 2026-09-13: ram_enough() used to check /proc/meminfo's
# MemAvailable (total system RAM), not the actual free space of the
# RAM-backed destination (/dev/shm) the caller is about to copy into.
# Those are different numbers whenever /dev/shm's own tmpfs size is capped
# below total RAM - which is always true in Docker unless --shm-size is
# set explicitly, and can happen on bare metal too. The real run reported
# 338GB of system memory free (correctly, by the old check) immediately
# before `cp: No space left on device` copying an 83GB database into a
# container whose /dev/shm was capped at 4GB.

test_that("ram_enough returns TRUE when the destination has plenty of room", {
  small_file_dir = withr::local_tempdir()
  writeLines("x", file.path(small_file_dir, "f.txt"))
  # /tmp (or wherever R's own tempdir() resolves to) should have far more
  # than a few bytes free on any real machine, including CI runners.
  expect_true(ram_enough(small_file_dir, destination = tempdir()))
})

test_that("ram_enough returns FALSE when path clearly wouldn't fit (via safe_margin)", {
  # Rather than needing to actually exhaust real disk space (unreliable
  # and slow to set up in a test), an absurdly large safe_margin makes
  # even a tiny file "not fit" deterministically - the comparison being
  # tested (avail > dbsize * safe_margin) doesn't care which side made it
  # false.
  small_file_dir = withr::local_tempdir()
  writeLines("x", file.path(small_file_dir, "f.txt"))
  expect_false(ram_enough(small_file_dir, destination = tempdir(), safe_margin = 1e15))
})

test_that("ram_enough returns FALSE and warns when the destination's free space can't be determined", {
  small_file_dir = withr::local_tempdir()
  writeLines("x", file.path(small_file_dir, "f.txt"))
  log = local_log_capture()
  expect_false(ram_enough(small_file_dir, destination = "/no/such/path/at/all"))
  expect_true(any(grepl("Could not determine available space", log())))
})
