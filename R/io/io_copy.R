# Copying a directory or a file.
io_copy = function(old_name, new_name) {
  if (!file.exists(old_name)) {
    logger::log_warn(paste(old_name, ": no such file or directory")) 
    return(invisible())
  }
  if (dir.exists(old_name)) {
    io_create_dirs(new_name)
  }
  x = file.copy(from = old_name, 
            to = new_name, 
            recursive = TRUE)
}
