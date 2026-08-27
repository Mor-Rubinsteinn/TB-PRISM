# Removing files that must be symbolic links (e.g. the fastq shortcuts
# MTBseq reads from), refusing to touch any path that turns out to be a
# real file instead, so a matching/pattern bug can't delete original data.
# Files that don't exist are silently ignored (nothing to remove).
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
