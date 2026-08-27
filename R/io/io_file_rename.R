# renaming  directories and files.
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
  
  for (i in seq_len(length(old_names)))
    file.rename(old_names[i], new_names[i])
  
  return(invisible(NULL))
}
