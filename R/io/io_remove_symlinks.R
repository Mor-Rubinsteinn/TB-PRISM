# Removing files that must be symbolic links (e.g. the fastq shortcuts
# MTBseq reads from), refusing to touch any path that turns out to be a
# real file instead, so a matching/pattern bug can't delete original data.
# Files that don't exist are silently ignored (nothing to remove).
#' Remove a set of paths that are expected to be symbolic links, refusing to delete real files
#'
#' A safety-guarded cleanup: only paths that resolve as actual symlinks
#' ([Sys.readlink()] returns a non-empty target) are deleted. A path that
#' exists but is a real file (not a symlink) means something is wrong in a
#' way this function can't safely reason past, so it aborts (via
#' [log_abort()]) rather than deleting it, since a matching/pattern bug
#' upstream could otherwise cause original data to be destroyed. Paths that
#' don't exist at all are silently ignored.
#'
#' @param files Character vector of paths expected to be symbolic links.
#' @param step_name Name of the calling pipeline step, used to label any
#'   abort message.
#' @return `NULL`, invisibly. Called for its side effect of removing
#'   symlinks.
#' @noRd
io_remove_symlinks = function(files, step_name = "") {
  if (length(files) == 0) return(invisible(NULL))

  target = Sys.readlink(files)
  is_missing = is.na(target)
  is_link = !is_missing & nzchar(target)
  not_link = !is_missing & !is_link

  # Finding a real file where only a symlink should exist means something
  # is wrong in a way this function can't safely reason past - aborting
  # rather than continuing with an unexpected file still in place (which
  # could, for example, still get picked up as a stray sample by whatever
  # this cleanup was meant to prevent).
  if (any(not_link))
    log_abort(step_name = step_name,
              msg = paste(
                c("Refusing to delete the following files: they are not",
                  "symbolic links, so deleting them could destroy real data.",
                  "Please check them manually:",
                  files[not_link]), collapse = "\n"))

  if (any(is_link))
    io_file_remove(files[is_link])
}
