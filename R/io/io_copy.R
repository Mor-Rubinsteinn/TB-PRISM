# Copying a directory or a file.
#' Recursively copy a file or directory, so the destination holds the source's contents directly
#'
#' Unlike `file.copy(recursive = TRUE)`, which nests a copy of `old_name`
#' *inside* `new_name`, this recurses child-by-child so `new_name` ends up
#' holding `old_name`'s contents directly - the layout every caller expects.
#' Logs a warning (rather than erroring) and returns `FALSE` if `old_name`
#' doesn't exist or an individual file copy fails, so a partial failure
#' doesn't abort the whole tree copy.
#'
#' @param old_name Path to the source file or directory.
#' @param new_name Path to the destination file or directory.
#' @return Invisibly, `TRUE` if every file was copied successfully, `FALSE`
#'   if any part of the copy failed.
#' @noRd
io_copy = function(old_name, new_name) {
  if (!file.exists(old_name)) {
    logger::log_warn(paste(paste(old_name, collapse = "\n"), ": no such file or directory"))
    return(invisible(FALSE))
  }
  if (dir.exists(old_name)) {
    io_create_dirs(new_name)
    # Copying child-by-child (rather than file.copy(recursive=TRUE) on the
    # directory itself) so new_name ends up holding old_name's contents
    # directly, matching what every caller expects - file.copy() with
    # recursive=TRUE would instead nest a copy of old_name *inside*
    # new_name.
    ok = TRUE
    for (f in list.files(old_name))
      ok = io_copy(old_name = file.path(old_name, f),
                  new_name = file.path(new_name, f)) && ok
    return(invisible(ok))
  }
  ok = file.copy(from = old_name, to = new_name)
  if (!ok)
    logger::log_warn(paste("Failed to copy", old_name, "to", new_name))
  return(invisible(ok))
}
