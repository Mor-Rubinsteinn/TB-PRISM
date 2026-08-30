# renaming  directories and files.
#' Rename/move a batch of files or directories, creating destination parents as needed
#'
#' Pairs `old_names[i]` with `new_names[i]` and renames each in turn.
#' Missing source paths are dropped (with a warning) rather than aborting
#' the whole batch. Destination parent directories are created up front via
#' [io_create_dirs()]. Aborts (via [log_abort()]) if `old_names` and
#' `new_names` differ in length, or if any individual [file.rename()] call
#' fails - most commonly an "Invalid cross-device link" when source and
#' destination sit on different filesystems/mounts, which is common on HPC
#' setups that mix scratch/home/master_dir mounts.
#'
#' @param old_names Character vector of existing file/directory paths.
#' @param new_names Character vector of destination paths, same length and
#'   order as `old_names`.
#' @param step_name Name of the calling pipeline step, used to label any
#'   abort message logged via [log_abort()].
#' @return `NULL`, invisibly. Called for its side effect of renaming files.
#' @noRd
io_rename = function(old_names, new_names, step_name) {
  if (length(old_names) != length(new_names))
    log_abort(step_name = step_name,
              msg = paste("Error while renaming files/directories:\n",
                          "The number of old names is different than",
                          "the number of new names.\n",
                          "old names:\n", paste(old_names, collapse= "\n"),
                          "new names:\n", paste(new_names, collapse= "\n"))
              )

  x = file.exists(old_names)
  if (any(!x)) {
    # old_names[!x]: the ones that do NOT exist - this used to read old_names[x]
    # (the ones that DO exist), reporting the wrong files as missing.
    logger::log_warn(paste(paste(old_names[!x], collapse = "\n"), ": no such file or directory"))
    old_names = old_names[x]
    new_names = new_names[x]
  }
  if (length(old_names) == 0)
    logger::log_warn(paste0(step_name, ":\n No file or directory to rename"))
  
  for (d in dirname(new_names))
    io_create_dirs(d)
  
  for (i in seq_len(length(old_names))) {
    ok = file.rename(old_names[i], new_names[i])
    # file.rename() returns FALSE (not an error) on failure - most commonly
    # "Invalid cross-device link" when source and destination are on
    # different filesystems/mounts, which is common on HPC setups that mix
    # scratch/home/master_dir mounts. Left unchecked, the pipeline would
    # proceed as though the rename succeeded.
    if (!ok)
      log_abort(step_name = step_name,
                msg = paste0("Failed to rename ", old_names[i], " to ",
                            new_names[i], ". This can happen when the source ",
                            "and destination are on different filesystems."))
  }

  return(invisible(NULL))
}
