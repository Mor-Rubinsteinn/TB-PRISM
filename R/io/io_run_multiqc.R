io_run_multiqc = function(dir, env = "multiqc") {
  cmd = paste0("multiqc -o ", shQuote(dir), "/ ", shQuote(dir), "/")
  if (!is.null(env))
    x = system(paste0("conda run -n ", shQuote(env), " ", cmd)) else 
    x = system(cmd)
  if (x != 0) {
    logger::log_warn("MultQC Failed")
  }
}