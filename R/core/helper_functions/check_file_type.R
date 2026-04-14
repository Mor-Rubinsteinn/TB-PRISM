# Getting a name of a file and checking if its name matches one of the desired patterns
check_file_type = function(myfile, patterns) {
  if (length(myfile) == 0) return(TRUE)
  myfile = basename(myfile)
  for (pattern in patterns) {
    m <- regexec(pattern, myfile)
    res <- regmatches(myfile, m)[[1]]
    if (length(res) > 0)
      return(TRUE)
  }
  return(FALSE)
}

