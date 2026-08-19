# Lightweight cross-process mutex based on atomic directory creation.
# dir.create() fails if the directory already exists, and that check-and-
# create is atomic on POSIX filesystems, which makes it usable as a lock
# without any extra package dependency.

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

io_release_lock = function(lockdir) {
  unlink(lockdir, recursive = TRUE)
}

# Runs `fn` while holding an exclusive lock on `lockfile`. The lock is
# released even if `fn` errors. Any read-modify-write sequence on a shared
# master_dir file (catalogs, cumulative tables) should be wrapped in this to
# prevent two concurrent pipeline runs from corrupting it.
io_with_lock = function(lockfile, fn, timeout = 300) {
  lockdir = io_acquire_lock(lockfile, timeout = timeout)
  on.exit(io_release_lock(lockdir))
  fn()
}
