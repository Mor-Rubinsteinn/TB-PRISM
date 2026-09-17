#' Symlink a Snakefile into the working directory and run it via `snakemake`
#'
#' Snakemake expects its Snakefile in (or specified relative to) the
#' current working directory, so this first symlinks `snakefile` to
#' `./<basename(snakefile)>` via [io_import_files()] (which overwrites a
#' stale symlink left by a previous run, keeping it pointed at the current
#' install's Snakefile) - but refuses (via `stop()`) to touch that
#' destination if it already exists as a real file rather than a symlink,
#' to avoid silently destroying an unrelated file that happens to share the
#' name. Then runs `snakemake --snakefile <snakefile> --cores <n>
#' --printshellcmds --show-failed-logs --rerun-incomplete` via
#' [io_run_external()], erroring (via `stop()`) if it exits non-zero.
#'
#' @param env Name of the conda environment Snakemake is installed in
#'   (default `"snakemake"`), passed to [io_run_external()].
#' @param snakefile Path to the Snakefile to run.
#' @param nc Number of cores to use, resolved via [get_n_cores()]; falls
#'   back to `1` if that resolves to less than 1 (or nothing).
#' @param ref_genome Path to the reference genome FASTA, passed through as
#'   Snakemake's `--config ref_genome=<path>` for `snakefiles/Snakefile`'s
#'   `calling`/`snp_normalization` rules to read as `config["ref_genome"]`.
#'   Passed explicitly (rather than the Snakefile locating it via a
#'   `../../<filename>` relative path from the working directory, as it
#'   used to) because the reference genome is now bundled with the package
#'   (see [io_bundled_data_path()]), not necessarily two directories up
#'   from wherever Snakemake happens to run.
#' @param bedfile Path to the resistance-regions BED file, passed through
#'   as Snakemake's `--config bedfile=<path>` for `snakefiles/Snakefile`'s
#'   `bed_intersection` rule to read as `config["bedfile"]`. Passed
#'   explicitly for the same reason as `ref_genome` - it's bundled under
#'   `dependencies/resistance_catalog/` now, not necessarily two
#'   directories up from wherever Snakemake happens to run.
#' @return `NULL`, invisibly. Called for its side effect of running
#'   Snakemake.
#' @noRd
io_run_snakemake = function(env = "snakemake", snakefile, nc, ref_genome, bedfile) {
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
           "--printshellcmds", "--show-failed-logs", "--rerun-incomplete",
           "--config", shQuote(paste0("ref_genome=", ref_genome)),
           shQuote(paste0("bedfile=", bedfile)))
  res = io_run_external("snakemake", args, env = env)
  if (res$status != 0)
    stop(paste("Snakemake failed with exit code ", res$status, ". Check logs above."))
}