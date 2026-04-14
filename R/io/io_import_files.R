# importing files to destination directory, under destination names

io_import_files = function(
    input_files,
    destination_dir,
    destination_filenames,
    mode, 
    overwrite = TRUE
) {
  if (!dir.exists(destination_dir)) dir.create(destination_dir, recursive = T)
  destination_filenames <- file.path(destination_dir, destination_filenames)
  
  if (overwrite) {
    file.remove(destination_filenames[file.exists(destination_filenames)])
  }
  
  if (mode == "copy") {
           for (i in seq_len(length(input_files)))
             file.copy(input_files[i], destination_filenames[i])
  } else {
    if (mode == "symlink") {
      for (i in seq_len(length(input_files)))
      file.symlink(input_files[i], destination_filenames[i])
    } else 
      stop(paste("Invalid mode", mode))
  }
  destination_filenames
}