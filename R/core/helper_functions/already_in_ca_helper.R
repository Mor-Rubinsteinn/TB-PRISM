already_in_ca_helper = function(dir,
                                id,
                                filename_pattern,
                                step_name = "Comparative analysis") {
  
  preexist = io_find_preexist(dir = dir,
                              id = id,
                              filename_pattern = filename_pattern, 
                              step_name = step_name)[[1]]
  if (length(preexist) > 0) {
    # Dealing with broken symbolic links leading to non-existing files
    if (sum(!file.exists(preexist))) {
      io_file_remove(preexist[!file.exists(preexist)])
      preexist = preexist[file.exists(preexist)]
    }
    if (length(preexist) > 0) {
      preexist = normalizePath(preexist)
      return(dirname(dirname(preexist)))
    }
  }
  return(NULL)
}

