io_run_snakemake = function(env, snakefile, nc) {
  io_import_files(input_files = snakefile, 
                  destination_dir = ".", 
                  destination_filenames = basename(snakemakefile), 
                  mode = "symlink")
  
  threads = get_n_cores(nc)
  if (length(threads) <1 || threads <1)
    threads = 1
  # system(paste("conda activate", env))
  system(paste("snakemake --cores", threads, "--printshellcmds --show-failed-logs"))
  # system("conda deactivate")
}