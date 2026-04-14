# Preparing a directory with new sequences to analyse:
step_new_seqrun <- function(input_files,
                            config) {
  step_name = "Step: New sequencing run"
  message(step_name)
  
  # 1. Validate inputs
  input_files <- io_list_input_files(input_files, config$filename_patterns$fastq_patterns)

  # 2. Build metadata
  metadata <-  get_sample_info(input_files, config$filename_patterns$fastq_patterns)

  # 3. Create directory structure
  io_create_dirs(config$dirs$this_project$project_dir, config$dirs$this_project$fastqfiles_dir)
  
  new_filenames = fastq_uniformat(input_files, patterns = config$filename_patterns)
  
  # 4. Import files
  imported_files <- io_import_files(
    input_files = input_files,
    destination_dir = file.path(config$dirs$this_project$project_dir, 
                                config$dirs$this_project$fastqfiles_dir),
    destination_filenames = new_filenames,
    mode = config$parameters$import_mode
  )
  
  # 5. Write metadata
    io_write_tsv(
    metadata,
      file.path(config$dirs$this_project$project_dir, 
                config$filenames$metadata)
  )
  cat("\n")
  invisible(metadata)
}