# Running FastQC quality control analysis
io_run_fastqc <- function(input_files, outputdir, nc=NULL,
                          step_name = "Fastqc quality control") {
  nc = get_n_cores(nc)
  nc = suppressWarnings(as.integer(nc))

  args = c("-o", shQuote(outputdir))
  if (is.numeric(nc) && nc > 0)
    args = c(args, "--threads", nc)
  args = c(args, shQuote(input_files))

  res = io_run_external("fastqc", args)
  if (res$status != 0)
    log_abort(step_name = step_name, msg = paste("command failed:\n", res$cmd_str))
}


