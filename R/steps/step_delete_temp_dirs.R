#' Delete intermediate directories to free disk space
#'
#' Interactively prompts the user to confirm deletion of large intermediate
#' directories (BAM files, Trimmed reads, Snakemake logs, etc.) that are no
#' longer needed once the pipeline has completed successfully. Directories that
#' do not exist are silently skipped.
#'
#' @param config Named list of pipeline configuration loaded from the YAML
#'   files in `inst/dependencies/` (see [load_config()]). The confirmation
#'   prompt below is skipped when `config$parameters$delete_temp_dirs_policy`
#'   is `"auto_confirm"`, and deletion is skipped entirely when it is
#'   `"skip"`; any other value (including unset) prompts on stdin (see
#'   `read_yes_no()`) - under `Rscript`/Docker this only actually reaches
#'   a human if stdin is connected to something (e.g. `docker run -i`);
#'   with nothing connected, it falls back to leaving the directories in
#'   place (with a logged explanation of how to change that), which is why
#'   this step is a no-op when run fully unattended unless the policy is
#'   set explicitly.
#' @param temp_dirs Character vector of directory names (relative to the
#'   project directory) to delete. Defaults to `c("snakemake_logs", "Mpileup",
#'   "Bam", "Trimmed", "GATK_Bam", "Joint", "Amend", "Groups")`.
#'   "Groups" is deleted only if is is are empty
#' @param project_dir Path to this sequencing run's project directory.
#'
#' @return Invisibly returns `NULL`.
#' @export
step_delete_temp_dirs <- function(config,
                                  temp_dirs = c("snakemake_logs",
                                                "Mpileup",
                                                "Bam",
                                                "Trimmed",
                                                "GATK_Bam",
                                                "Joint",
                                                "Amend", 
                                                "Groups"
                                                ),
                                  project_dir) {

  step_name = "Step: Delete temprorary dirs"
  
  
  project_dir = normalizePath(file.path(project_dir))
  # Find which directories actually exist
  dirs_to_delete <- file.path(project_dir, temp_dirs)
  exists <- dir.exists(dirs_to_delete)

  if (!any(exists)) {
    logger::log_info("No temporary directories found. Nothing to delete.")
    return(invisible(NULL))
  }
  dirs_to_delete <- dirs_to_delete[exists]
   
  if ("Groups" %in% dirs_to_delete) {
    if (length(list.files("Groups")) >0)
      dirs_to_delete = setdiff(dirs_to_delete, "Groups")
  }

  
  # If we have NTMs, we may want to use their trimmed files later
  if ("Trimmed" %in% basename(dirs_to_delete)) {
    kraken_summary_file = file.path(project_dir, 
                                    config$dirs$this_project$read_taxonomy_dir, 
                                    config$filenames$kraken_summary$summary_file)
    kraken_summary = io_read_table(kraken_summary_file)
    metadatafile = file.path(project_dir,
                             config$filenames$metadata)
    metadata = io_read_table(filename = metadatafile)
    mtbc = is_mtbc(metadata,
                kraken_summary,
                config$parameters$cutoffs$mtbseq$kraken)
    
    if (any(!mtbc$good)) {
      if (config$parameters$keep_NTM_trimmed  == "ask_user") {
        msg1 = "The following samples are suspected NTMs."
        msg2 = "Do you want to keep their trimmed files:"
        msg3 = paste(metadata$ID[!mtbc$good], collapse ="\n")
        x = ask_user(msg = paste(msg1, msg2, "\n", msg3), 
                     options = c("Yes", "No", "Quit"))
        if (x == "Quit") {
          log_abort(step_name = step_name, 
                    msg = paste(msg1, msg3, "User chose to quit.", sep = "\n"))
        } else keep_NTM_trimmed = x == "Yes"
      } else 
        keep_NTM_trimmed = config$parameters$keep_NTM_trimmed  == "TRUE"
      
      if (keep_NTM_trimmed) {
        msg = "The Trimmed files of the following samples will be permanently deleted:"
        msg = paste(c(msg, metadata$ID[mtbc$good]), collapse ="\n")
        logger::log_info(msg)
        files_to_delete = io_find_preexist(dir = file.path(project_dir, 
                                                           config$dirs$this_project$trimmed_dir), 
                                           sampleids = paste(metadata$ID, metadata$LibNumber, sep = "_")[mtbc$good],
                                           filename_pattern = c(config$filename_patterns$fastq_patterns$trimmomatic, 
                                                                config$filename_patterns$fastq_patterns$trimmomatic_nolibnum, 
                                                                config$filename_patterns$fastq_patterns$trimmomatic_no_pair), 
                                           step_name = step_name, 
                                           check_exist = FALSE, true_path = FALSE)
        for (f in files_to_delete)
          io_file_remove(f)
        
        dirs_to_delete = dirs_to_delete[!basename(dirs_to_delete) == "Trimmed"]
        logger::log_info("The Trimmed files of samples that are not pure MTBC are NOT deleted.")
      }
    }
  }
  
  
  
  # Ask for confirmation
  msg = "\nThe following directories will be permanently deleted:\n"
  msg = paste(msg, paste0("  ", dirs_to_delete, collapse = "\n"), "\n", sep = "\n")
  logger::log_info(msg)

  # Deciding whether to proceed. delete_temp_dirs_policy makes this an
  # explicit, configurable choice: "auto_confirm" deletes without asking,
  # "skip" always leaves the directories in place, and "ask_user" (or
  # anything unset/unrecognized) prompts interactively.
  policy = config$parameters$delete_temp_dirs_policy
  if (is.null(policy)) policy = "ask_user"

  if (!policy %in% c("auto_confirm", "skip", "ask_user")) {
    logger::log_warn(paste("Unknown delete_temp_dirs_policy:", policy,
                           "- defaulting to ask_user"))
    policy = "ask_user"
  }

  proceed = switch(policy,
    auto_confirm = TRUE,
    skip = FALSE,
    ask_user = {
      answer = read_yes_no("Proceed? [y/N]: ")
      # NA: stdin had nothing to read at all (see read_yes_no()) - nobody
      # was there to answer, whether this is a real interactive session or
      # not (confirmed directly: `docker run -i`, keeping stdin connected
      # and readable, is what actually lets someone answer here; without
      # it stdin is closed immediately, same as any other unattended run).
      # Falling back to leaving the directories in place - the safe choice
      # for something this hard to undo - with a clear explanation of how
      # to change that, rather than aborting the whole run over a
      # disk-cleanup step that isn't load-bearing for pipeline correctness
      # (unlike ask_user()'s other call sites, which do abort when nobody
      # can answer - this one is deliberately more forgiving).
      if (is.na(answer)) {
        logger::log_warn(paste(
          "delete_temp_dirs_policy is 'ask_user' (the default), but",
          "nothing answered the deletion prompt above - if you're running",
          "this in Docker, add -i to `docker run` (or -it for a normal",
          "terminal prompt) so there's a real stdin to read an answer",
          "from, or set delete_temp_dirs_policy to 'auto_confirm' in",
          "parameters.yml to delete these directories automatically",
          "instead, or to 'skip' to leave them in place without this",
          "message. Leaving them in place for now."))
        FALSE
      } else answer
    }
  )

  if (!proceed) {
    logger::log_info("Deletion cancelled.\n")
    return(invisible(NULL))
  }
  
  # Delete confirmed directories
  for (d in dirs_to_delete) {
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
