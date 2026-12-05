#' Did this run skip Kraken2?
#'
#' @param config Pipeline configuration (see [load_config()]).
#' @return `TRUE` when `read_taxonomy_policy` is `"skip"`.
#' @noRd
kraken_skipped = function(config) {
  identical(config$parameters$read_taxonomy_policy, "skip")
}

#' Read this run's Kraken2 summary table, or NULL when Kraken2 was skipped
#'
#' The steps after read_taxonomy (map, mtbseq, write_reports,
#' delete_temp_dirs) read the summary to check that each sample is
#' M. tuberculosis complex. With `read_taxonomy_policy: skip` there is no
#' summary, and they get `NULL`, which [is_mtbc()] and
#' [get_taxonomy_info()] treat as "not checked".
#'
#' @param project_dir Path to this sequencing run's project directory.
#' @param config Pipeline configuration (see [load_config()]).
#' @return The summary as a data frame, or `NULL`.
#' @noRd
read_project_kraken_summary = function(project_dir, config) {
  if (kraken_skipped(config)) return(NULL)
  io_read_table(normalizePath(file.path(
    project_dir,
    config$dirs$this_project$read_taxonomy_dir,
    config$filenames$kraken_summary$summary_file)))
}
