io_run_snakemake = function(env = "snakemake", snakefile, nc) {
  dest = basename(snakefile)
  # io_import_files() below overwrites any existing file at `dest` by
  # default - fine for a stale symlink left by a previous run (the point
  # is to keep it pointed at the current install's Snakefile), but it
  # would silently destroy a real file that happened to already exist
  # under this name in the project directory. Refusing that case rather
  # than guessing.
  if (file.exists(dest)) {
    target = Sys.readlink(dest)
    if (is.na(target) || !nzchar(target))
      stop("Refusing to overwrite ", normalizePath(dest),
          ": it already exists and is not a symbolic link.")
  }

  io_import_files(input_files = snakefile,
                  destination_dir = ".",
                  destination_filenames = dest,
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