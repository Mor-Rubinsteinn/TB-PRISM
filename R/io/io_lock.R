# Lightweight cross-process mutex based on atomic directory creation.
# dir.create() fails if the directory already exists, and that check-and-
# create is atomic on POSIX filesystems, which makes it usable as a lock
# without any extra package dependency.
#
# A lock can be permanently stranded by anything that kills the holding
# process abruptly rather than through a normal R error unwind (an OOM
# kill, `docker stop`, a container just exiting) - only a normal error
# unwind runs io_with_lock()'s on.exit()-based release. Confirmed directly
# (2026-09-13): a run failed with "No space left on device" copying a
# Kraken2 database into a too-small /dev/shm while holding the lock on
# Taxa_summary_all.tsv, and the container exiting abruptly left that lock
# directory stranded on the host (it lives inside the bind-mounted
# master_dir, so it outlives the --rm'd container) - blocking every
# subsequent run, in a new container or otherwise, until removed by hand.
#
# io_acquire_lock() now records who created a lock and when, so a timeout
# error can tell a human how old the lock actually is (a lock that's hours
# old is obviously abandoned; a few seconds old might not be) instead of
# just pointing at the directory with zero context. Auto-recovery
# (treating an old-enough lock as abandoned rather than waiting/erroring)
# is available via `max_age`, but stays opt-in per call site rather than a
# blanket default: whether some number of seconds is "obviously too long"
# genuinely depends on the operation (a full-genome MST comparison can
# legitimately run far longer than a catalog update), and getting this
# wrong risks two processes both believing they hold the lock at once -
# which, unlike a stuck lock, can actually corrupt a shared catalog file.
# Nothing calling io_with_lock() today opts into it.

#' Acquire a cross-process lock by atomically creating a lock directory
#'
#' Implements a lightweight mutex: `dir.create()` fails if the directory
#' already exists, and that check-and-create is atomic on POSIX filesystems,
#' so no extra locking package/dependency is needed. Polls every
#' `poll_interval` seconds until the lock directory can be created, or
#' errors out once `timeout` seconds have elapsed - the error message
#' includes how old the existing lock actually is (and who created it, if
#' that could be determined) to help a human decide with confidence
#' whether it's safe to remove by hand.
#'
#' If `max_age` is finite, a lock already older than `max_age` seconds is
#' treated as abandoned as soon as it's noticed (rather than waiting out
#' the full `timeout`, or erroring): it's removed, with a warning naming
#' its age and who created it, and acquisition proceeds normally. Off
#' (`Inf`) by default - see the note above on why this is opt-in.
#'
#' @param lockfile Path used as the base name for the lock; the actual lock
#'   directory created is `paste0(lockfile, ".lock")`.
#' @param timeout Maximum time, in seconds, to keep polling before giving up
#'   and erroring (default `300`).
#' @param poll_interval Time, in seconds, to sleep between retries (default
#'   `0.5`).
#' @param max_age Maximum age, in seconds, before an existing lock is
#'   treated as abandoned rather than waited on (default `Inf`, i.e. never).
#' @return The path of the created lock directory.
#' @noRd
io_acquire_lock = function(lockfile, timeout = 300, poll_interval = 0.5, max_age = Inf) {
  lockdir = paste0(lockfile, ".lock")
  # Several call sites lock a file under a master_dir subdirectory that
  # may not exist yet on a fresh install (Taxa_summary_all/, the
  # master-level Resistance/ archive, a Comparative_analysis draft
  # level's Clusters/, ...). Without this, dir.create(lockdir) below
  # fails on every single poll for a reason that has nothing to do with
  # another process holding the lock - the parent directory doesn't
  # exist at all - and this function can't tell that apart from "someone
  # else has it", so it silently polls for the entire timeout and then
  # reports a misleading "could not acquire lock" error with no hint that
  # the real problem is a missing directory. Confirmed directly
  # (2026-09-13): exactly this happened to Taxa_summary_all.tsv on a
  # fresh master_dir - stuck for the full 300s, then a lock-timeout error
  # that had nothing to do with a competing lock. Idempotent and safe
  # even if another process creates the same directory at the same
  # moment (showWarnings = FALSE; dir.create() no-ops on an
  # already-existing directory).
  dir.create(dirname(lockdir), recursive = TRUE, showWarnings = FALSE)
  start = Sys.time()
  unexplained_failures = 0
  repeat {
    reason = NULL
    created = withCallingHandlers(
      dir.create(lockdir),
      warning = function(w) {
        reason <<- conditionMessage(w)
        invokeRestart("muffleWarning")
      })
    if (created) {
      io_write_lock_info(lockdir)
      return(lockdir)
    }

    # dir.create() failing doesn't by itself mean another run holds the
    # lock. It also fails when this process can't write in the directory -
    # e.g. a master_dir subdirectory that a Docker run as root created
    # (confirmed 2026-11-26: Taxa_summary_all/ owned by root:root, mode
    # 755). That used to be treated as a held lock: polled for the whole
    # timeout, then reported as "could not acquire lock", pointing at a
    # .lock directory that didn't exist. So only wait when the lock really
    # exists; otherwise stop at once and say why.
    held = dir.exists(lockdir) ||
      (!is.null(reason) && grepl("already exists", reason, fixed = TRUE))
    if (!held) {
      # The lock may have been released between the failed dir.create()
      # and the check above, in which case simply trying again works. A
      # writable directory with repeated unexplained failures is not that.
      unexplained_failures = unexplained_failures + 1
      if (file.access(dirname(lockdir), 2) == 0 && unexplained_failures < 3)
        next
      stop(io_describe_lock_failure(lockfile, lockdir, reason), call. = FALSE)
    }
    unexplained_failures = 0

    info = io_read_lock_info(lockdir)
    age = io_lock_age(info)

    if (is.finite(max_age) && !is.null(age) && age > max_age) {
      logger::log_warn(paste0(
        "Removing lock on ", lockfile, " (", io_describe_lock(info, age),
        ") - older than max_age (", max_age, "s), treating it as abandoned."))
      unlink(lockdir, recursive = TRUE)
      next
    }

    if (as.numeric(difftime(Sys.time(), start, units = "secs")) > timeout)
      stop("Could not acquire lock on ", lockfile, " within ", timeout,
           " seconds (", io_describe_lock(info, age), "). If no other ",
           "TB-PRISM run is active, remove ", lockdir, " manually and retry.")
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

# Records who created a lock and when, purely for the timeout error
# message's benefit - never read back to make an acquisition decision on
# its own (only io_acquire_lock()'s max_age check does, and that's
# opt-in). Plain "key: value" lines, not a structured format, so a lock
# left behind can still be inspected/understood by a human with nothing
# more than `cat` while deciding whether to remove it by hand.
io_write_lock_info = function(lockdir) {
  info = c(
    paste("pid:", Sys.getpid()),
    paste("hostname:", Sys.info()[["nodename"]]),
    paste("acquired_at:", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"))
  )
  writeLines(info, file.path(lockdir, "info"))
}

# Best-effort read of io_write_lock_info()'s file - NA (every field
# individually) if it's missing (a lock from before this existed) or
# unparseable, rather than erroring while trying to produce a better error
# message for something else entirely.
io_read_lock_info = function(lockdir) {
  path = file.path(lockdir, "info")
  fields = list(pid = NA_character_, hostname = NA_character_, acquired_at = NA)
  if (!file.exists(path)) return(fields)
  lines = tryCatch(readLines(path, warn = FALSE), error = function(e) character())
  for (line in lines) {
    kv = strsplit(line, ": ", fixed = TRUE)[[1]]
    if (length(kv) != 2) next
    if (kv[1] == "acquired_at")
      fields$acquired_at = tryCatch(as.POSIXct(kv[2], format = "%Y-%m-%dT%H:%M:%S%z"),
                                    error = function(e) NA)
    else if (kv[1] %in% names(fields))
      fields[[kv[1]]] = kv[2]
  }
  fields
}

# Age in seconds since a lock was acquired, or NULL if that isn't known
# (info missing/unparseable) - distinct from NA so callers can tell
# "unknown" apart from a genuine (if unlikely) zero-or-negative age.
io_lock_age = function(info) {
  if (is.null(info) || length(info$acquired_at) == 0 || is.na(info$acquired_at))
    return(NULL)
  as.numeric(difftime(Sys.time(), info$acquired_at, units = "secs"))
}

# Human-readable fragment for error/warning messages, e.g.
# "created 6.2 hours ago by process 1234 on host abc123" - degrades
# gracefully to whatever subset of that is actually known.
io_describe_lock = function(info, age) {
  parts = character()
  if (!is.null(age))
    parts = c(parts, paste("created", io_format_duration(age), "ago"))
  who = character()
  if (!is.na(info$pid)) who = c(who, paste("process", info$pid))
  if (!is.na(info$hostname)) who = c(who, paste("host", info$hostname))
  if (length(who) > 0) parts = c(parts, paste("by", paste(who, collapse = " on ")))
  if (length(parts) == 0) return("no information available about who created it or when")
  paste(parts, collapse = " ")
}

# Error message for a lock that couldn't be created for a reason other than
# another run holding it: names the directory, why it failed, who owns it
# and who this process runs as, and how to fix the usual case (a directory
# created by root).
io_describe_lock_failure = function(lockfile, lockdir, reason) {
  dir = dirname(lockdir)
  why = if (is.null(reason)) "" else
    paste0(" (", sub("^.*reason '([^']*)'.*$", "\\1", reason), ")")
  me = tryCatch(Sys.info()[["effective_user"]], error = function(e) NA)
  msg = paste0("Cannot lock ", lockfile, ": could not create ", lockdir, why,
               ". This is not a lock held by another TB-PRISM run.")
  if (!dir.exists(dir))
    return(paste0(msg, " The directory ", dir, " does not exist and could ",
                  "not be created; check that its parent directory exists ",
                  "and is writable."))
  fi = file.info(dir, extra_cols = TRUE)
  msg = paste0(msg, " ", dir, " belongs to ", fi$uname, ":", fi$grname,
               " with permissions ", format(fi$mode), ", and this process ",
               "runs as ", me, ".")
  if (file.access(dir, 2) != 0)
    msg = paste0(msg, " It needs permission to write there. If a Docker ",
                 "run as root created it, give it back with: ",
                 "sudo chown -R \"$(id -u):$(id -g)\" ", dir)
  msg
}

io_format_duration = function(seconds) {
  if (seconds < 60) return(paste(round(seconds), "seconds"))
  if (seconds < 3600) return(paste(round(seconds / 60, 1), "minutes"))
  if (seconds < 86400) return(paste(round(seconds / 3600, 1), "hours"))
  paste(round(seconds / 86400, 1), "days")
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
#' @param max_age Passed through to [io_acquire_lock()]; opt-in, off
#'   (`Inf`) by default.
#' @return The return value of `fn()`.
#' @noRd
io_with_lock = function(lockfile, fn, timeout = 300, max_age = Inf) {
  lockdir = io_acquire_lock(lockfile, timeout = timeout, max_age = max_age)
  on.exit(io_release_lock(lockdir))
  fn()
}
