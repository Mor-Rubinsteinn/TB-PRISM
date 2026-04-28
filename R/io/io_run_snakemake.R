io_run_snakemake = function(env, snakefile, nc) {
  io_import_files(input_files = snakefile, 
                  destination_dir = ".", 
                  destination_filenames = basename(snakefile), 
                  mode = "symlink")
  
  threads = get_n_cores(nc)
  if (length(threads) <1 || threads <1)
    threads = 1

  status = system(paste("snakemake --cores", threads, "--printshellcmds --show-failed-logs"))
  if (status != 0)
    stop("Snakemake failed with exit code ", status, ". Check logs above.")
}