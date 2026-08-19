# Running FastQC quality control analysis
io_run_fastqc <- function(input_files, outputdir, nc=NULL, 
                          step_name = "Fastqc quality control") {
  cmd = paste("fastqc -o", shQuote(outputdir))

  for (f in input_files)
    cmd = paste(cmd, shQuote(f))
  nc = get_n_cores(nc)
  nc = suppressWarnings(as.integer(nc))
  if (is.numeric(nc) && nc>0)
    cmd = paste(cmd, "--threads", nc)
  
  logger::log_info(cmd)
  x = tryCatch(system(cmd))
  if (x !=0)
    log_abort(step_name = step_name, msg = paste("command failed:\n", cmd))
}


