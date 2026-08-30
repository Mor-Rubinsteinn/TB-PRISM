# importing files to destination directory, under destination names

#' Copy or symlink a set of input files into a destination directory under new names
#'
#' Creates `destination_dir` if needed, then for each `input_files[i]`
#' either copies it or creates a symlink to it at
#' `destination_dir/destination_filenames[i]`, depending on `mode`. Each
#' destination is only removed (when `overwrite = TRUE`) immediately before
#' its own copy/symlink is attempted, rather than clearing every matching
#' destination up front - so a failure partway through only affects files
#' not yet reached, instead of leaving every not-yet-processed destination
#' missing. In `"symlink"` mode, a destination that's already a symlink to
#' the same (normalized) target is left alone rather than being
#' recreated. Aborts via `stop()` if an individual copy/symlink fails, or
#' via [log_abort()] if `mode` is neither `"copy"` nor `"symlink"`.
#'
#' @param input_files Character vector of source file paths.
#' @param destination_dir Directory to import the files into; created if it
#'   doesn't already exist.
#' @param destination_filenames Character vector, same length as
#'   `input_files`, of the filenames (not full paths) each input should be
#'   imported as.
#' @param mode Either `"copy"` (physically duplicate each file) or
#'   `"symlink"` (create a symbolic link to the original).
#' @param overwrite If `TRUE` (default), remove a pre-existing file at the
#'   destination path before writing the new one.
#' @param step_name Name of the calling pipeline step, used to label any
#'   abort message for an invalid `mode`.
#' @return Character vector of the full destination file paths, in the same
#'   order as `input_files`.
#' @noRd
io_import_files = function(
    input_files,
    destination_dir,
    destination_filenames,
    mode, 
    overwrite = TRUE, 
    step_name = ""
) {
  if (!dir.exists(destination_dir)) dir.create(destination_dir, recursive = T)
  destination_filenames <- file.path(destination_dir, destination_filenames)

  # Removing each destination right before its own copy/symlink is
  # attempted, rather than clearing every matching destination upfront -
  # so a failure partway through the loop only affects files not yet
  # reached, instead of leaving every not-yet-processed destination
  # missing (previous content deleted, new content never written).
  if (mode == "copy") {
           for (i in seq_len(length(input_files))) {
             if (overwrite && file.exists(destination_filenames[i]))
               file.remove(destination_filenames[i])
             ok = file.copy(input_files[i], destination_filenames[i])
             if (!all(ok))
               stop("File copy failed for: ", input_files[i])
           }
  } else {
    if (mode == "symlink") {
      for (i in seq_len(length(input_files))) {
        if (file.exists(destination_filenames[i])) {
          if (normalizePath(destination_filenames[i]) ==
              normalizePath(input_files[i])) next
          if (overwrite) file.remove(destination_filenames[i])
        }
        ok = file.symlink(input_files[i], destination_filenames[i])
        if (!all(ok))
          stop("File symbolic link failed for: ", input_files[i])
      }
     } else
      log_abort(step_name = step_name,
                msg = paste("Invalid mode", mode))
  }
  destination_filenames
}