#' Find all fastq files in a directory, including subdirectories
#'
#' `list.dirs()` includes `fqdir` itself, so this already covers top-level
#' fastq files as well as any in subdirectories - no separate top-level
#' `list.files()` scan is needed.
#'
#' @param fqdir Path to the directory to search.
#' @param fastq_pattern Regex pattern identifying a fastq file name.
#' @return Character vector of normalized, absolute paths to every matching
#'   file found in `fqdir` or its subdirectories.
#' @noRd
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