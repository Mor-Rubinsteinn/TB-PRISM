# Getting a name of a directory, an expected pattern of file names and a list of 
# sample IDs. Checking for which IDs there is already an extisting file, with a 
# name matching the pattern inside the directory.
# Returning the IDs that already have a file.
io_find_preexist <- function(dir, sampleids, filename_pattern, n=1) {
  l = list.files(dir, pattern = filename_pattern, full.names = T)
  ind = lapply(sampleids, function(id)
    grep(id, basename(l)))
  return(sampleids[sapply(ind, length) ==n])
}


