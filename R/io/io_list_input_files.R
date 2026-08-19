# Getting a list of files and/or directories with files, 
# and a pattern of file name. 
# Returning a list of valid input files
io_list_input_files <- function(input_files, 
                                patterns, 
                                step_name  = "Not defined") {
  
  dirs = input_files[dir.exists(input_files)]
  input_files = input_files[!dir.exists(input_files)]
  
  # Checking that the files names follow the expected pattern
  if (length(input_files) > 0)
    input_files = input_files[sapply(basename(input_files), 
                                     check_file_type, patterns = patterns)]
  
  
  # Getting all files inside of directories given in the input
  for (d in dirs) {
    files = list.files(d, full.names = T)
    if (length(files) >0) 
      files = files[sapply(basename(files), check_file_type, patterns = patterns)]
    input_files = c(input_files, files)
  }
  
  
  # Checking that all files names are unique
  filenames = basename(input_files)
  if (any(duplicated(filenames))) {
    dupname = unique(filenames[duplicated(filenames)])
    log_abort(step_name = step_name, 
              msg = paste(c("These files appear more than once:",
                            dupname), collapse = "\n"))
  }
  
  input_files[file.exists(input_files)]
}


