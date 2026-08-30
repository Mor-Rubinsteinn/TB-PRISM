# Running FastQC quality control analysis
#' Run FastQC quality control on a set of input read files
#'
#' Builds and runs a `fastqc -o <outputdir> [--threads N] <input_files...>`
#' command via [io_run_external()]. Aborts (via [log_abort()]) if FastQC
#' exits with a non-zero status.
#'
#' @param input_files Character vector of paths to the FASTQ files to
#'   analyze.
#' @param outputdir Directory FastQC should write its reports into.
#' @param nc Number of cores to use, or `NULL` to resolve via
#'   [get_n_cores()]; only passed as `--threads` if it resolves to a
#'   positive integer.
#' @param step_name Name of the calling pipeline step, used to label any
#'   abort message (default `"Fastqc quality control"`).
#' @return `NULL`, invisibly. Called for its side effect of running FastQC.
#' @noRd
io_run_fastqc <- function(input_files, outputdir, nc=NULL,
                          step_name = "Fastqc quality control") {
  nc = get_n_cores(nc)
  nc = suppressWarnings(as.integer(nc))

  args = c("-o", shQuote(outputdir))
  if (is.numeric(nc) && nc > 0)
    args = c(args, "--threads", nc)
  args = c(args, shQuote(input_files))

  res = io_run_external("fastqc", args)
  if (res$status != 0)
    log_abort(step_name = step_name, msg = paste("command failed:\n", res$cmd_str))
}


