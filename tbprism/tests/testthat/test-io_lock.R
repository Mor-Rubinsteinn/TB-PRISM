# Regression tests for a real bug found running the pipeline in a Docker
# container on 2026-09-13: a lock left behind by a run that failed while
# holding it (a "No space left on device" cp error, followed by the
# container exiting abruptly rather than through a normal R error unwind)
# permanently blocked every later run with nothing but "remove this
# directory manually" and no way to tell whether that was actually safe.

test_that("io_with_lock releases the lock after fn succeeds", {
  lockfile = file.path(withr::local_tempdir(), "f")
  result = io_with_lock(lockfile, function() 42)
  expect_equal(result, 42)
  expect_false(dir.exists(paste0(lockfile, ".lock")))
})

test_that("io_acquire_lock succeeds even when the lock's parent directory doesn't exist yet", {
  # The actual regression: this used to fail every single poll (for a
  # reason unrelated to another process holding the lock) and eventually
  # time out with a misleading "could not acquire lock" error.
  missing_dir = file.path(withr::local_tempdir(), "not_created_yet")
  lockfile = file.path(missing_dir, "f")
  expect_false(dir.exists(missing_dir))

  lockdir = io_acquire_lock(lockfile, timeout = 2)
  on.exit(unlink(lockdir, recursive = TRUE))

  expect_true(dir.exists(missing_dir))
  expect_true(dir.exists(lockdir))
})

test_that("io_with_lock releases the lock even if fn errors", {
  lockfile = file.path(withr::local_tempdir(), "f")
  expect_error(io_with_lock(lockfile, function() stop("boom")), "boom")
  expect_false(dir.exists(paste0(lockfile, ".lock")))
})

test_that("io_acquire_lock records pid/hostname/acquired_at on success", {
  lockfile = file.path(withr::local_tempdir(), "f")
  lockdir = io_acquire_lock(lockfile)
  on.exit(unlink(lockdir, recursive = TRUE))

  info = io_read_lock_info(lockdir)
  expect_equal(info$pid, as.character(Sys.getpid()))
  expect_equal(info$hostname, Sys.info()[["nodename"]])
  expect_true(!is.na(info$acquired_at))
  expect_lt(io_lock_age(info), 5)
})

test_that("a timed-out acquisition names the lock's age and creator, not just the path", {
  lockfile = file.path(withr::local_tempdir(), "f")
  held_lockdir = io_acquire_lock(lockfile)
  on.exit(unlink(held_lockdir, recursive = TRUE))

  err = tryCatch(io_acquire_lock(lockfile, timeout = 1, poll_interval = 0.2),
                 error = function(e) e)
  expect_true(inherits(err, "error"))
  expect_match(conditionMessage(err), "created [0-9.]+ seconds ago")
  expect_match(conditionMessage(err), paste0("process ", Sys.getpid()))
  expect_match(conditionMessage(err), Sys.info()[["nodename"]], fixed = TRUE)
})

test_that("a lock with no info file (predating this feature) still degrades to a sensible message", {
  lockfile = file.path(withr::local_tempdir(), "f")
  lockdir = paste0(lockfile, ".lock")
  dir.create(lockdir)  # no info/ written - mimics an older lock format

  err = tryCatch(io_acquire_lock(lockfile, timeout = 1, poll_interval = 0.2),
                 error = function(e) e)
  expect_true(inherits(err, "error"))
  expect_match(conditionMessage(err), "no information available", fixed = TRUE)
})

test_that("max_age treats an old-enough lock as abandoned instead of waiting it out", {
  lockfile = file.path(withr::local_tempdir(), "f")
  lockdir = paste0(lockfile, ".lock")
  dir.create(lockdir)
  # Backdate acquired_at well past the max_age this test uses, without
  # waiting in real time for a lock to actually age.
  writeLines(c("pid: 999999", "hostname: some-other-host",
              paste("acquired_at:", format(Sys.time() - 3600, "%Y-%m-%dT%H:%M:%S%z"))),
            file.path(lockdir, "info"))

  log = local_log_capture()
  start = Sys.time()
  new_lockdir = io_acquire_lock(lockfile, timeout = 300, max_age = 60)
  # add = TRUE: a bare on.exit() call replaces every on.exit handler
  # already registered on this frame, including the one
  # local_log_capture() just registered (via withr::defer()) to restore
  # the logger's default appender - confirmed directly: omitting add=TRUE
  # here left the logger stuck on this test's own capturing closure,
  # silently swallowing test-io_run_trimmomatic.R's log_warn() output in
  # every subsequent test run afterward.
  on.exit(unlink(new_lockdir, recursive = TRUE), add = TRUE)

  expect_lt(as.numeric(difftime(Sys.time(), start, units = "secs")), 5)
  expect_true(any(grepl("older than max_age", log())))
})

test_that("max_age never kicks in when left at its Inf default", {
  # The safety property that matters most: nothing changes for any
  # existing caller unless it explicitly opts in.
  lockfile = file.path(withr::local_tempdir(), "f")
  held_lockdir = io_acquire_lock(lockfile)
  on.exit(unlink(held_lockdir, recursive = TRUE))
  # Backdate it to look ancient - still must not be auto-cleared by a
  # caller that didn't ask for max_age.
  writeLines(c(paste("acquired_at:", format(Sys.time() - 1e6, "%Y-%m-%dT%H:%M:%S%z"))),
            file.path(held_lockdir, "info"))

  expect_error(io_acquire_lock(lockfile, timeout = 1, poll_interval = 0.2))
  expect_true(dir.exists(held_lockdir))
})
