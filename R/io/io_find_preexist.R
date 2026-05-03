# Getting a name of a directory, an expected pattern of file names and a list of 
# sample IDs. Checking for which IDs there is already an extisting file 
# name matching the pattern inside the directory.
# Returning the IDs that already have a file.
io_find_preexist <- function(dir, sampleids, filename_pattern, step_name) {
  l = list.files(dir, pattern = filename_pattern, full.names = T)
  preexist = lapply(sampleids, function(id)
    l[grep(id, basename(l))])
  names(preexist) = sampleids
  ul = unlist(preexist)
  if (sum(duplicated(ul))>0)
    log_abort(step_name = step_name, 
              paste(ul[duplicated(ul)], "match more than one ID."))
  return(preexist)
}

io_check_preexist <- function(dir, sampleids, filename_pattern, n=1, , step_name) {
  preexist = io_find_preexist(dir, sampleids, filename_pattern, step_name)
  return(names(which(sapply(preexist, length) ==n)))
}

