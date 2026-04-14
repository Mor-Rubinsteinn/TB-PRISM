# Running FastQC quality control analysis
io_run_fastqc <- function(input_files, outputdir, nc=NULL) {
  cmd = paste("fastqc -o", outputdir)
  if (!as.integer(nc)) cmd = paste(cmd, "-t", nc)
  
  for (f in input_files)
    cmd = paste(cmd, f)
  nc = get_n_cores(nc)
  nc = suppressWarnings(as.integer(nc))
  if (is.numeric(nc) && nc>0)
    cmd = paste(cmd, "--threads", nc)
  system(cmd)
}


