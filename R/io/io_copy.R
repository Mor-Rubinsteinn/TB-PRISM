# Copying a directory or a file.
io_copy = function(old_name, new_name) {
  if (!file.exists(old_name)) {
    logger::log_warn(paste(paste(old_name, collapse = "\n"), ": no such file or directory"))
    return(invisible())
  }
  if (dir.exists(old_name)) {
    io_create_dirs(new_name)
    for (f in list.files(old_name))
      io_copy(old_name = file.path(old_name,f), 
              new_name = file.path(new_name,f))
    
  }
  x = file.copy(from = old_name, 
            to = new_name, 
            recursive = TRUE)
}
