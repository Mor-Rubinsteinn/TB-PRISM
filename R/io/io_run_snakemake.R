io_run_snakemake = function(env, snakefile, nc) {
  io_import_files(input_files = snakefile, 
                  destination_dir = ".", 
                  destination_filenames = basename(snakefile), 
                  mode = "symlink", 
                  step_name = "Resistance")
  
  threads = get_n_cores(nc)
  if (length(threads) <1 || threads <1)
    threads = 1

  status = system(paste("snakemake --cores", threads, "--printshellcmds --show-failed-logs"))
  if (status != 0)
    log_abort(step_name = "Resistance", 
              msg = paste("Snakemake failed with exit code ", status, ". Check logs above."))
}