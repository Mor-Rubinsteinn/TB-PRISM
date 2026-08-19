io_run_multiqc = function(dir, env = "multiqc") {
  outdir = paste0(dir, "/")
  args = c("-o", shQuote(outdir), shQuote(outdir))
  res = io_run_external("multiqc", args, env = env)
  if (res$status != 0) {
    logger::log_warn("MultQC Failed")
  }
}