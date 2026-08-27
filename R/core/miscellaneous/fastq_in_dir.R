# Getting an path to a directory.
# Returning the paths to all the fastq files in it
fastqfiles_in_dir = function(fqdir, fastq_pattern){
  # list.dirs() includes fqdir itself, so this already covers top-level
  # fastq files as well as any in subdirectories - no separate top-level
  # list.files() scan needed.
  d = list.dirs(fqdir)
  fqfiles = lapply(d, list.files, pattern = fastq_pattern, full.names = TRUE)
  fqfiles = unlist(fqfiles)
  if (length(fqfiles) == 0)
    stop(paste("No FASTQ files found in", fqdir))
  return(normalizePath(fqfiles))
}