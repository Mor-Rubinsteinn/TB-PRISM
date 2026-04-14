# Getting the path in which this pipeline is installed.
# This is important so that scripts know where to look for files, 
# when they need to use source(), or when looking for config files.
get_pipeline_root <- function() {
  if (exists("snakemake")) {
    return(normalizePath(file.path(snakemake@scriptdir, "..")))
  }
  
  args <- commandArgs()
  f <- args[grep("^--file=", args)]
  if (length(f) == 1) {
    this_file <- normalizePath(sub("^--file=", "", f))
    return(dirname(dirname(this_file)))
  }
  
  stop("Cannot determine pipeline root")
}
