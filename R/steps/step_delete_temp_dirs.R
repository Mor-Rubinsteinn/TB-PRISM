step_delete_temp_dirs <- function(config,
                                  temp_dirs = c("snakemake_logs",
                                                "Mpileup",
                                                "Bam",
                                                "Trimmed",
                                                "GATK_Bam")) {
  
  project_dir = normalizePath(file.path(config$dirs$this_project$project_dir))
  # Find which directories actually exist
  dirs_to_delete <- file.path(run_dir, temp_dirs)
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
  msg =  "\nThe following directories will be permanently deleted:\n"
  msg = paste(msg, paste0("  ", found, collapse = "\n"),"\n", sep = "\n")
  
  cat(msg)
  
  x = ask_usr(paste0(msg, "Proceed? [y/N]:"))
  
  # answer <- readline(prompt = "Proceed? [y/N]: ")
  
  if (!tolower(answer) %in% c("y", "yes")) {
    logger::log_info("Deletion cancelled by user.")
    cat("Deletion cancelled.\n")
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
