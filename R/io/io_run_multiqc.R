#' Run MultiQC over a directory of QC reports, using that directory as both input and output
#'
#' Runs `multiqc -o <dir>/ <dir>/` via [io_run_external()], aggregating
#' whatever per-tool QC reports (e.g. FastQC output) already sit in `dir`
#' into a single MultiQC report written back into the same directory.
#' Aborts (via [log_abort()]) if MultiQC exits with a non-zero status -
#' MultiQC's summary stats file is a required input to
#' `step_MTBseq.R`'s QC-cutoff sample filtering, not just a convenience
#' report, so a silent failure here would surface later as a confusing
#' "file not found" several steps downstream instead of pointing at the
#' actual cause.
#'
#' @param dir Directory containing the QC reports to summarize; also where
#'   MultiQC's output is written.
#' @param env Name of the conda environment MultiQC is installed in
#'   (default `"multiqc"`), passed to [io_run_external()].
#' @param step_name Name of the calling pipeline step, used to label any
#'   abort message (default `"Fastqc quality control"`).
#' @return `NULL`, invisibly. Called for its side effect of running
#'   MultiQC.
#' @noRd
io_run_multiqc = function(dir, env = "multiqc", step_name = "Fastqc quality control") {
  outdir = paste0(dir, "/")
  args = c("-o", shQuote(outdir), shQuote(outdir))
  res = io_run_external("multiqc", args, env = env)
  if (res$status != 0)
    log_abort(step_name = step_name, msg = paste("command failed:\n", res$cmd_str))
  # MultiQC moves its output into place from a temporary directory, which
  # drops the setgid bit of a group-shared directory, so a file written
  # into it afterwards gets the user's own group. See io_match_parent_group().
  io_match_parent_group(dir)
}
