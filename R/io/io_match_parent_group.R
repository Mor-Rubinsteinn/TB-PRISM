#' Let the group write what a run creates in a group-shared master_dir
#'
#' A `master_dir` with the setgid bit (e.g. one inside a shared folder of
#' group `users`) is meant to be shared through its group: everything
#' created inside gets that group. Whether the group can also write to it
#' depends on the umask of the session running the pipeline, and the common
#' default `022` (also RStudio Server's) takes group write away. So for a
#' group-shared `master_dir`, this clears the group bits of the umask, giving
#' the group the same permissions as the owner on everything the run, and
#' the tools it runs, create. Otherwise it changes nothing.
#'
#' @param master_dir Path to `master_dir`.
#' @return The previous umask, to restore with `Sys.umask()`, if it was
#'   changed; otherwise `NULL`.
#' @noRd
io_group_shared_umask = function(master_dir) {
  if (is.null(master_dir) || length(master_dir) != 1 || !dir.exists(master_dir))
    return(NULL)
  setgid = strtoi("2000", 8L)
  if (bitwAnd(as.integer(file.info(master_dir)$mode), setgid) == 0)
    return(NULL)
  old = Sys.umask(NA)
  group_bits = strtoi("070", 8L)
  if (bitwAnd(as.integer(old), group_bits) == 0)
    return(NULL)
  Sys.umask(as.octmode(bitwAnd(as.integer(old), bitwNot(group_bits))))
  old
}

#' Give everything under a group-shared directory that directory's group
#'
#' In a group-shared directory (one with the setgid bit set, e.g. a
#' `master_dir` inside a shared folder of group `users`), everything created
#' inside gets the directory's group, and new subdirectories get the setgid
#' bit too, so the group can read and write everything. Some tools break
#' this: MultiQC writes its output in a temporary directory and moves it
#' into place, so its `multiqc_data/` directory loses the setgid bit and a
#' file written into it afterwards gets the user's own group instead.
#'
#' If `dir` has the setgid bit, this gives every file and directory under it
#' `dir`'s group, and every directory under it the setgid bit. If `dir`
#' doesn't have the setgid bit (a directory that isn't shared through a
#' group), it does nothing. Only the group and the setgid bit change; other
#' permissions are left as they are. A file that can't be changed (one that
#' belongs to someone else) is left as it is, with a warning in the log.
#'
#' @param dir Path to a directory.
#' @return Invisibly, the paths that were changed.
#' @noRd
io_match_parent_group = function(dir) {
  setgid = strtoi("2000", 8L)
  info = file.info(dir, extra_cols = TRUE)
  if (is.na(info$isdir) || !info$isdir ||
      bitwAnd(as.integer(info$mode), setgid) == 0)
    return(invisible(character(0)))
  gid = info$gid

  paths = list.files(dir, recursive = TRUE, include.dirs = TRUE,
                     full.names = TRUE, all.files = TRUE, no.. = TRUE)
  if (length(paths) == 0) return(invisible(character(0)))
  # Symlinks: changing one would change its target, which may be outside dir.
  paths = paths[!nzchar(Sys.readlink(paths))]
  infos = file.info(paths, extra_cols = TRUE)

  changed = character(0)
  failed = character(0)
  for (i in seq_along(paths)) {
    p = paths[i]
    ok = tryCatch({
      did = FALSE
      if (infos$gid[i] != gid) {
        fs::file_chown(p, group_id = gid)
        did = TRUE
      }
      mode = as.integer(infos$mode[i])
      if (isTRUE(infos$isdir[i]) && bitwAnd(mode, setgid) == 0) {
        if (!Sys.chmod(p, as.octmode(bitwOr(mode, setgid)), use_umask = FALSE))
          stop("chmod failed")
        did = TRUE
      }
      if (did) changed = c(changed, p)
      TRUE
    }, error = function(e) FALSE)
    if (!ok) failed = c(failed, p)
  }
  if (length(failed) > 0)
    logger::log_warn(paste0(
      "Could not give these the group of ", dir, " (", info$grname, "):\n ",
      paste(failed, collapse = "\n ")))
  invisible(changed)
}
