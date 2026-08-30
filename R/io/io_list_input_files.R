# Getting a list of files and/or directories with files,
# and a pattern of file name.
# Returning a list of valid input files
#' Expand a mix of file and directory paths into a flat, filtered, de-duplicated file list
#'
#' Accepts a vector that can mix plain file paths and directory paths.
#' Directories are expanded to their contents; every candidate file (whether
#' passed directly or found inside a directory) is kept only if its basename
#' matches `patterns` (checked via [check_file_type()]). Aborts (via
#' [log_abort()]) if the same basename would appear more than once in the
#' result, since that would make it ambiguous which file a downstream step
#' should use. Finally drops any path that no longer exists on disk.
#'
#' @param input_files Character vector of file and/or directory paths.
#' @param patterns Pattern(s) passed through to [check_file_type()] to
#'   decide whether a given filename is a valid input.
#' @param step_name Name of the calling pipeline step, used to label any
#'   abort message for duplicate filenames.
#' @return Character vector of the surviving, existing input file paths.
#' @noRd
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


