#' Classify reads taxonomically with Kraken2
#'
#' Runs Kraken2 on trimmed paired-end FASTQ files to assign read-level taxonomy.
#' Samples with existing Kraken2 reports are skipped. Optionally loads the
#' Kraken database into a RAM-disk for faster repeated queries. Summarises the
#' most abundant taxa per sample and updates the project-wide taxonomy summary
#' file, respecting the update policy in `config$parameters$update_policy$kraken`.
#' With `read_taxonomy_policy: skip`, Kraken2 is not run and the later steps
#' treat every sample as M. tuberculosis complex.
#'
#' @param config Named list of pipeline configuration loaded from the YAML
#'   files in `inst/dependencies/` (see [load_config()]).
#' @param project_dir Path to this sequencing run's project directory.
#'
#' @return Invisibly returns `NULL`.
#' @export
step_read_taxonomy <- function(config,
                               project_dir) {
  
  step_name = "Step: Read taxonomy (kraken2)"

  # 1. Get metadata
  metadatafile = file.path(project_dir,
                           config$filenames$metadata)
  metadata = io_read_table(filename = metadatafile)

  # Kraken2 turned off (read_taxonomy_policy: skip): no reports, no summary,
  # and nothing added to master_dir's table of all Kraken2 results. The
  # later steps then treat every sample as M. tuberculosis complex (see
  # read_project_kraken_summary()).
  if (kraken_skipped(config)) {
    logger::log_info(paste("Kraken2 skipped (read_taxonomy_policy: skip):",
                           "the species is not checked, and every sample is",
                           "treated as M. tuberculosis complex."))
    metadata$kraken_report_file = ""
    metadata$top_species = ""
    io_write_tsv(metadata, metadatafile)
    logger::log_info("\n")
    return(invisible(metadata))
  }

  # 2. Validate inputs
  input_files <- io_list_input_files(c(metadata$R1_trimmed, metadata$R2_trimmed),
                                     config$filename_patterns$fastq_patterns,
                                     step_name = step_name)

  # 3. Create results directory
  read_taxonomy_dir = file.path(project_dir,
                                config$dirs$this_project$read_taxonomy_dir)
  io_create_dirs(read_taxonomy_dir)

  # 4. Find sample IDs for which the analysis was already run.
  # We don't need to run it again
  report_pattern = config$filename_patterns$kraken_report_pattern
  preexist = io_check_preexist(dir = read_taxonomy_dir,
                               sampleids = metadata$ID,
                               filename_pattern = report_pattern, 
                               step_name = step_name)
  if (length(preexist) >0) {
    # Checking that the pre-existing reports have a species line
    reportfiles =  io_list_input_files(read_taxonomy_dir, 
                                       patterns = report_pattern, 
                                       step_name = step_name)
    preexist = preexist[sapply(preexist, function(id) {
      idfile = reportfiles[grep(paste0("^", id, "_"), basename(reportfiles))]
      if (file.exists(idfile)) {
        x = io_read_table(idfile, header = F, 
                          col.names = c("read_percentage", "clade_reads", "direct_reads", 
                                        "rank", "taxid", "taxname"))
        return("S" %in% x$rank)
      }
      return(FALSE)
    })]
    
  }
   
  if (length(preexist) > 0) {
    logger::log_info(paste(c("Already have kraken2 reports for:",preexist), collapse = "\n"))
    logger::log_info("\n")
  }

  metadata1 = metadata[!metadata$ID %in% preexist,]

  # 5. Checking if there is enough free memory to load kraken database to the
  # ram memory. Copying kraken database to run saves the need to load it time and
  # time again for each sample.
  if (config$parameters$kraken_db_load == "memory_map" & nrow(metadata1) > 1) {
    message = "Copying kraken database to ram memory"
    memory_map = io_copy_path_to_ram(config$parameters$kraken_db_path)
  } else memory_map = FALSE

  # Ensuring the RAM-copied kraken database is always removed, even if
  # io_run_kraken2() errors out and aborts the pipeline, so a failed run
  # doesn't leave a multi-GB database stuck in /dev/shm indefinitely.
  if (memory_map)
    on.exit(io_rm_from_ram(config$parameters$kraken_db_path), add = TRUE)

  # 6. Run kraken2 on each pair of fastq files
  if (nrow(metadata1) > 0) {
    metadata1 = io_run_kraken2(metadata = metadata1,
                              output_dir = read_taxonomy_dir,
                              kraken_db_path = config$parameters$kraken_db_path,
                              report_pattern = report_pattern,
                              memory_map = memory_map,
                              nc = config$parameters$nc)
  }

  # 8. Checking that all samples have report files and updating metadata file
  preexist = io_find_preexist(dir = read_taxonomy_dir,
                              sampleids = metadata$ID,
                              filename_pattern = report_pattern,
                              step_name = step_name)
  has_report = sapply(preexist, length) == 1
  # A sample already marked failed upstream (e.g. quality_trim skipped it
  # because its input was corrupt) was never expected to get a kraken2
  # report - io_run_kraken2() correctly skips it too - so it shouldn't
  # abort the whole pipeline here. Only a missing report for a sample that
  # ISN'T already known-failed is a real problem.
  already_failed = !is.na(metadata$Failed_reason) & nzchar(metadata$Failed_reason)
  still_missing = names(which(!has_report))
  still_missing = setdiff(still_missing, metadata$ID[already_failed])
  if (length(still_missing) > 0)
    log_abort(step_name = step_name,
              msg = paste(c("Missing report kraken2 report files for:",
                            still_missing), sep = "\n"))
  metadata$kraken_report_file = ""
  metadata$kraken_report_file[metadata$ID %in% names(which(has_report))] =
    normalizePath(unlist(preexist[has_report]))

  io_write_tsv(metadata,
               file.path(project_dir,
                         config$filenames$metadata))

  # 9. Creating a summary file with top results for each sample
  kraken_summary = io_summarize_kraken_reports(metadata,
                                               top_taxa = config$parameters$top_taxa)

  # 10. Exporting the summary
  read_taxonomy_dir =
    normalizePath(file.path(
      project_dir,
      config$dirs$this_project$read_taxonomy_dir))

  io_write_tsv(kraken_summary,
               filename = file.path(read_taxonomy_dir,
                              config$filenames$kraken_summary$summary_file))
  metadata$top_species = ""
  for (id in metadata$ID) {
    if (id %in% kraken_summary$SampleID)
      metadata$top_species[metadata$ID==id] = 
        kraken_summary$`1st species`[kraken_summary$SampleID == id]
  }
  io_write_tsv(metadata,
               file.path(project_dir,
                         config$filenames$metadata))
  
  

  # 11. Updateing the file with kraken results from all sequencing runs.
  # This whole read-modify-write sequence is locked because kraken_all_file
  # is shared across every project's pipeline run: without the lock, two
  # runs updating it concurrently could interleave writes and corrupt it.
  # The directory is created first and the file may not exist yet, both on
  # the first run into a new master_dir, where normalizePath() otherwise
  # warned "No such file or directory".
  kraken_all_dir = file.path(config$dirs$master_dir, config$dirs$all$kraken_summary)
  io_create_dirs(kraken_all_dir)
  kraken_all_file = normalizePath(
    file.path(normalizePath(kraken_all_dir),
              config$filenames$kraken_summary$summary_all_file),
    mustWork = FALSE)

  io_with_lock(kraken_all_file, function() {
    #   11.a.  Reading the file with kraken results from all sequencing runs.
    # On a fresh install this file doesn't exist yet - the lock's parent
    # directory now gets created (see io_acquire_lock()), but that's just
    # the directory, not the file itself. io_read_table_or_null() (not
    # io_read_table()) tolerates that: compare_kraken_results() and
    # update_all_kraken() already treat a NULL all_kraken as "no previous
    # results" / "return new_kraken as-is".
    all_kraken = io_read_table_or_null(kraken_all_file)

    #   11.b. Comparing previous results to current ones
    kraken_compare = compare_kraken_results(kraken = kraken_summary,
                                            all_kraken = all_kraken,
                                            kraken_compare_cutoffs = config$parameters$cutoffs$kraken_compare)

    # 11.c Adding the information of the project directory to the new results
    kraken_summary$dir = normalizePath(read_taxonomy_dir)


    #   11.d Adding new results to previous ones.
    #  For samples that already have previous results,
    #  deciding according to policy.
    all_kraken = update_all_kraken(new_kraken = kraken_summary,
                                   all_kraken = all_kraken,
                                   kraken_compare = kraken_compare,
                                   update_policy = config$parameters$update_policy$kraken)

    # 11 e. updating the file with all kraken results from all runs:
    io_update_table(df = all_kraken,
                    filename = kraken_all_file,
                    max_backups = config$parameters$max_backups)
  })
  logger::log_info("\n")
  return(invisible(NULL))
}


