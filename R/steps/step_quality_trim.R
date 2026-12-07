#' Trim reads with Trimmomatic
#'
#' Runs Trimmomatic in paired-end mode on all samples in the project, using
#' the trimming parameters defined in `config$parameters$trim_param`. Samples
#' that already have trimmed files are skipped. Paths to the trimmed files are
#' added to the metadata table and written back to `sample_info.tsv`.
#' With `quality_trim_policy: skip` nothing is trimmed, and the raw reads'
#' paths are written in the trimmed-file columns instead, so the later steps
#' use the raw reads.
#'
#' @param config Named list of pipeline configuration loaded from the YAML
#'   files in `inst/dependencies/` (see [load_config()]).
#' @param project_dir Path to this sequencing run's project directory.
#'
#' @return Invisibly returns the updated sample metadata `data.frame`.
#' @export
step_quality_trim <- function(config,
                              project_dir) {
  
  step_name = "Step: Trimmomatic quality trimming"

  # 1. Validate inputs
  input_files <- io_list_input_files(
    file.path(project_dir, 
              config$dirs$this_project$fastqfiles_dir), 
    patterns = config$filename_patterns$fastq_patterns,
    step_name = step_name
      )
  
  # 2. get metadata
  metadata = io_read_table(file.path(project_dir,
                                     config$filenames$metadata))

  # Trimming turned off (quality_trim_policy: skip): the later steps read
  # the reads from the R1_trimmed/R2_trimmed columns, so point those at the
  # raw reads and stop here.
  if (identical(config$parameters$quality_trim_policy, "skip")) {
    logger::log_info("Trimming skipped (quality_trim_policy: skip): the raw reads are used as they are.")
    metadata$R1_trimmed = metadata$R1_raw_file
    metadata$R2_trimmed = metadata$R2_raw_file
    io_write_tsv(metadata, file.path(project_dir, config$filenames$metadata))
    logger::log_info("\n")
    return(invisible(metadata))
  }
  
  # 3. Create results directory
  trimmed_dir = file.path(project_dir, 
                          config$dirs$this_project$trimmed_dir)
  io_create_dirs(trimmed_dir, NULL)
  
  # 4. Find sample IDs for which we already have trimmed files. 
  # We don't need to run it again
  trimmed_pattern = config$filename_patterns$fastq_patterns$trimmomatic
  preexist = io_check_preexist(dir = trimmed_dir, 
                              sampleids = metadata$ID, 
                              filename_pattern = trimmed_pattern, 
                              n = 2)
  if (length(preexist) >0) {
    logger::log_info(paste(paste("Already have trimmed files for",preexist), collapse = "\n"))  
    logger::log_info("\n")
  }
  
  metadata1 = metadata[!metadata$ID %in% preexist,]

  # 5. Number of cores to use
  n_cores = get_n_cores(config$parameters$nc)
  
  # 6. Run Trimmomatic
  if (nrow(metadata1) > 0)
    io_run_trimmomatic(input_files = input_files, 
                     output_dir = trimmed_dir, 
                     sample_info = metadata1, 
                     trim_param = config$parameters$trim_param, 
                     n_cores = n_cores, 
                     step_name = step_name)  
  # 7. Adding trimmed files to metadata
  preexist = io_find_preexist(dir = trimmed_dir, 
                              sampleids = metadata$ID, 
                              filename_pattern = trimmed_pattern, 
                              step_name = step_name)
  metadata = add_trimmed_to_metadata(metadata = metadata, 
                                     preexist = preexist, 
                                    trimmed_pattern = trimmed_pattern)
  missing = names(which(sapply(preexist, length) != 2))
  metadata$Failed_reason[metadata$ID %in% missing] = "Trimming Failed"
  # 8. Write metadata
  io_write_tsv(
    metadata,
    file.path(project_dir, 
              config$filenames$metadata)
  )
  
  logger::log_info("\n")
  invisible(metadata)
}