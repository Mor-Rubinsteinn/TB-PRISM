#' Run MultiQC over a directory of QC reports, using that directory as both input and output
#'
#' Runs `multiqc -o <dir>/ <dir>/` via [io_run_external()], aggregating
#' whatever per-tool QC reports (e.g. FastQC output) already sit in `dir`
#' into a single MultiQC report written back into the same directory.
#' Unlike most other `io_run_*()` wrappers, a failure here only logs a
#' warning rather than aborting the pipeline - MultiQC is a convenience
#' summary, not a required input to later steps.
#'
#' @param dir Directory containing the QC reports to summarize; also where
#'   MultiQC's output is written.
#' @param env Name of the conda environment MultiQC is installed in
#'   (default `"multiqc"`), passed to [io_run_external()].
#' @return `NULL`, invisibly. Called for its side effect of running
#'   MultiQC.
#' @noRd
io_run_multiqc = function(dir, env = "multiqc") {
  outdir = paste0(dir, "/")
  args = c("-o", shQuote(outdir), shQuote(outdir))
  res = io_run_external("multiqc", args, env = env)
  if (res$status != 0) {
    logger::log_warn("MultQC Failed")
  }
}