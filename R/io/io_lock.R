# Lightweight cross-process mutex based on atomic directory creation.
# dir.create() fails if the directory already exists, and that check-and-
# create is atomic on POSIX filesystems, which makes it usable as a lock
# without any extra package dependency.

#' Acquire a cross-process lock by atomically creating a lock directory
#'
#' Implements a lightweight mutex: `dir.create()` fails if the directory
#' already exists, and that check-and-create is atomic on POSIX filesystems,
#' so no extra locking package/dependency is needed. Polls every
#' `poll_interval` seconds until the lock directory can be created, or
#' errors out once `timeout` seconds have elapsed - the error message tells
#' the user how to remove a stale lock directory manually if no other
#' TB-PRISM run is actually active.
#'
#' @param lockfile Path used as the base name for the lock; the actual lock
#'   directory created is `paste0(lockfile, ".lock")`.
#' @param timeout Maximum time, in seconds, to keep polling before giving up
#'   and erroring (default `300`).
#' @param poll_interval Time, in seconds, to sleep between retries (default
#'   `0.5`).
#' @return The path of the created lock directory.
#' @noRd
io_acquire_lock = function(lockfile, timeout = 300, poll_interval = 0.5) {
  lockdir = paste0(lockfile, ".lock")
  start = Sys.time()
  repeat {
    if (dir.create(lockdir, showWarnings = FALSE)) return(lockdir)
    if (as.numeric(difftime(Sys.time(), start, units = "secs")) > timeout)
      stop("Could not acquire lock on ", lockfile, " within ", timeout,
           " seconds. If no other TB-PRISM run is active, remove ",
           lockdir, " manually and retry.")
    Sys.sleep(poll_interval)
  }
}

#' Release a lock directory acquired by [io_acquire_lock()]
#'
#' @param lockdir Path of the lock directory to remove, as returned by
#'   [io_acquire_lock()].
#' @return The result of [unlink()] (invisibly `0` on success), called for
#'   its side effect of releasing the lock.
#' @noRd
io_release_lock = function(lockdir) {
  unlink(lockdir, recursive = TRUE)
}

# Runs `fn` while holding an exclusive lock on `lockfile`. The lock is
# released even if `fn` errors. Any read-modify-write sequence on a shared
# master_dir file (catalogs, cumulative tables) should be wrapped in this to
# prevent two concurrent pipeline runs from corrupting it.
#' Run a function while holding an exclusive lock, releasing it even on error
#'
#' Acquires the lock via [io_acquire_lock()], registers [io_release_lock()]
#' on exit (so the lock is always released, even if `fn` errors), then calls
#' `fn`. Any read-modify-write sequence on a shared `master_dir` file (e.g.
#' catalogs, cumulative tables) should be wrapped in this to prevent two
#' concurrent pipeline runs from corrupting it.
#'
#' @param lockfile Path used as the base name for the lock (see
#'   [io_acquire_lock()]).
#' @param fn A zero-argument function to run while the lock is held.
#' @param timeout Maximum time, in seconds, to wait to acquire the lock
#'   before erroring (default `300`).
#' @return The return value of `fn()`.
#' @noRd
io_with_lock = function(lockfile, fn, timeout = 300) {
  lockdir = io_acquire_lock(lockfile, timeout = timeout)
  on.exit(io_release_lock(lockdir))
  fn()
}
