#' Delete intermediate directories to free disk space
#'
#' Interactively prompts the user to confirm deletion of large intermediate
#' directories (BAM files, Trimmed reads, Snakemake logs, etc.) that are no
#' longer needed once the pipeline has completed successfully. Directories that
#' do not exist are silently skipped.
#'
#' @param config Named list of pipeline configuration loaded from the YAML
#'   files in `inst/dependencies/` (see [load_config()]).
#' @param temp_dirs Character vector of directory names (relative to the
#'   project directory) to delete. Defaults to `c("snakemake_logs", "Mpileup",
#'   "Bam", "Trimmed", "GATK_Bam")`.
#'
#' @return Invisibly returns `NULL`.
#' @export
step_delete_temp_dirs <- function(config,
                                  temp_dirs = c("snakemake_logs",
                                                "Mpileup",
                                                "Bam",
                                                "Trimmed",
                                                "GATK_Bam")) {
  step_name = "Delete temprorary dirs"
  
  
  project_dir = normalizePath(file.path(config$dirs$this_project$project_dir))
  # Find which directories actually exist
  dirs_to_delete <- file.path(project_dir, temp_dirs)
  exists <- dir.exists(dirs_to_delete)

  if (!any(exists)) {
    logger::log_info("No temporary directories found. Nothing to delete.")
    return(invisible(NULL))
  }

  # Report what will be deleted
  found <- dirs_to_delete[exists]
  logger::log_info("The following temporary directories will be deleted:")
  for (d in found)
    logger::log_info("  {d}")

  # Ask for confirmation
  msg = "\nThe following directories will be permanently deleted:\n"
  msg = paste(msg, paste0("  ", found, collapse = "\n"), "\n", sep = "\n")
  logger::log_info(msg)

  answer <- readline(prompt = "Proceed? [y/N]: ")

  if (!tolower(answer) %in% c("y", "yes")) {
    logger::log_info("Deletion cancelled by user.")
    logger::log_info("Deletion cancelled.\n")
    return(invisible(NULL))
  }
  
  # Delete confirmed directories
  for (d in found) {
    logger::log_info("Deleting {d}")
    success <- unlink(d, recursive = TRUE)
    if (success == 0)
      logger::log_info("Successfully deleted {d}")
    else
      logger::log_error("Failed to delete {d}")
  }
  
  logger::log_info("Temporary directory cleanup complete.")
  return(invisible(NULL))
}
