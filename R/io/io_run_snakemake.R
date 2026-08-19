io_run_snakemake = function(env = "snakemake", snakefile, nc) {
  io_import_files(input_files = snakefile, 
                  destination_dir = ".", 
                  destination_filenames = basename(snakefile), 
                  mode = "symlink", 
                  step_name = "Resistance")
  
  threads = get_n_cores(nc)
  if (length(threads) <1 || threads <1)
    threads = 1

  cmd = paste("snakemake --snakefile", shQuote(snakefile), "--cores", 
              threads, "--printshellcmds --show-failed-logs")
  if (!is.null(env))
    x = system(paste0("conda run -n ", shQuote(env), " ", cmd)) else 
    x = system(cmd)
  if (x != 0)
    stop(paste("Snakemake failed with exit code ", x, ". Check logs above."))
}