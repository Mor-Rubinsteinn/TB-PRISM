io_run_snakemake = function(env = "snakemake", snakefile, nc) {
  io_import_files(input_files = snakefile, 
                  destination_dir = ".", 
                  destination_filenames = basename(snakefile), 
                  mode = "symlink", 
                  step_name = "Resistance")
  
  threads = get_n_cores(nc)
  if (length(threads) <1 || threads <1)
    threads = 1

  args = c("--snakefile", shQuote(snakefile), "--cores", threads,
           "--printshellcmds", "--show-failed-logs", "--rerun-incomplete")
  res = io_run_external("snakemake", args, env = env)
  if (res$status != 0)
    stop(paste("Snakemake failed with exit code ", res$status, ". Check logs above."))
}