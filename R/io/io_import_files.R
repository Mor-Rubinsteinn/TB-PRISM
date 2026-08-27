# importing files to destination directory, under destination names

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