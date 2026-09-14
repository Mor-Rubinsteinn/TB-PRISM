#' Import and register a new sequencing run
#'
#' Validates input FASTQ files, extracts sample IDs and library numbers from
#' filenames, creates the project directory structure, renames files to a
#' uniform naming convention, and writes an initial `sample_info.tsv` metadata
#' table.
#'
#' @param input_files Character vector of paths to the raw FASTQ files for
#'   this run.
#' @param config Named list of pipeline configuration loaded from the YAML
#'   files in `inst/dependencies/` (see [load_config()]).
#' @param project_dir Path to this sequencing run's project directory.
#'
#' @return Invisibly returns the sample metadata `data.frame`.
#' @export
step_new_seqrun <- function(input_files,
                            config, 
                            project_dir) {
  step_name = "Step: New sequencing run"

  # 1. Validate inputs
  input_files <- io_list_input_files(input_files,
                                     config$filename_patterns$fastq_patterns,
                                     step_name = "New sequencing run")

  # io_list_input_files() silently returns character(0) if every candidate
  # file failed to match a valid FASTQ naming pattern or doesn't actually
  # exist (run_pipeline() itself already warns "No file <path>" per
  # missing entry in input_files_list before ever calling this) - without
  # this check, an empty input_files reaches check_pair() (via
  # get_sample_info() -> parse_fastq_filenames() below) and crashes with a
  # confusing "subscript out of bounds" (table(character(0), character(0))
  # has no columns to index into), instead of a message actually pointing
  # at the real problem. Confirmed directly: this is exactly what happens
  # when every file in input_files_list lives outside what's mounted into
  # a Docker container (a real, easy mistake to make - see the README's
  # Docker section).
  if (length(input_files) == 0)
    log_abort(step_name = step_name, msg = paste(
      "No valid input FASTQ files found - every path in input_files_list",
      "either doesn't exist or doesn't match a recognized FASTQ filename",
      "pattern. If you're running in a container, check that the",
      "directory the files actually live in is mounted (see the README's",
      "Docker section) - a file existing on the host isn't enough if its",
      "directory was never mounted in."))

  # 2. Build metadata
  metadata <-  get_sample_info(input_files, config$filename_patterns$fastq_patterns)

  # 3. Create directory structure
  io_create_dirs(project_dir, config$dirs$this_project$fastqfiles_dir)
  fastqdir = file.path(project_dir, 
            config$dirs$this_project$fastqfiles_dir)
  
  
  new_filenames = fastq_uniformat(filenames = input_files, 
                                  patterns = config$filename_patterns$fastq_patterns)
  
  # 4 Check if Fastq directory already has the fastq files
  preexists = lapply(new_filenames, function(f) {
    io_check_preexist(dir = fastqdir, sampleids = f, filename_pattern = f, n = 1)
  })
  preexists = unlist(preexists[sapply(preexists, length) == 1])
  missing_files = input_files[!new_filenames %in% preexists]
  
  # 5. Making sure that the fastq files are compressed
  # Fastq files must be compressed, otherwise fastqc won't work.
  is_gzip = sapply(missing_files, io_is_gzip)
  
  # 6. Import gzipped files
  if (any(is_gzip)) {
    logger::log_info("Creating symbolic links for gzipped input files")
    imported_files <- io_import_files(
        input_files = missing_files[is_gzip],
      destination_dir = fastqdir,
      destination_filenames = new_filenames[input_files %in% missing_files[is_gzip]],
      mode = config$parameters$import_mode, 
      step_name = step_name
    )
  }
  
  # 7. Import files that are not gzipped
  if (any(!is_gzip)) {
    logger::log_info("Copying input files that are not gzipped")
    unzipped_files <- io_import_files(
      input_files = missing_files[!is_gzip],
      destination_dir = fastqdir,
      destination_filenames = basename(missing_files[!is_gzip]),
      mode = "copy", # We must use copy instead of symlink, otherwise gzip will 
                     # crash because of too many levels of symbolic links
      step_name = step_name
    )
    # 8. Gzip files that are not gzipped
    logger::log_info("Gzip files that are not gzipped")
    zipped = character()
    for (f in unzipped_files)
      zipped = c(zipped, io_gzip_file(f))
    
    # changing to final names
    io_rename(old_names = zipped, 
              new_names = file.path(fastqdir, 
                                    new_filenames[input_files %in% missing_files[!is_gzip]]))
    
  }
  # 9. Add new names to metadata
  metadata$R1_raw_file = sapply(metadata$R1_original_path, function(f)
    file.path(fastqdir, new_filenames[input_files == f]))
  metadata$R2_raw_file = sapply(metadata$R2_original_path, function(f)
   file.path(fastqdir, new_filenames[input_files == f]))
  
  # 8. Write metadata
  metadatafile = file.path(project_dir, 
                          config$filenames$metadata)
  if (file.exists(metadatafile)) {
    old_metadata = io_read_table(metadatafile)
    # rows_upsert(), not full_join(): full_join() matches rows on every
    # column they have in common, so if even one derived column (e.g. a
    # raw-file path with a slightly different extension) differs between an
    # existing registration and a fresh one for the same sample, it fails
    # to recognize them as the same row and creates a duplicate instead of
    # updating it. Keying on ID+LibNumber (the sample's actual identity
    # everywhere else in the pipeline) avoids that: an existing sample's
    # row gets updated in place, a genuinely new sample gets inserted, and
    # columns old_metadata has that this run's metadata doesn't (e.g.
    # Failed_reason, added by a later step) are preserved untouched.
    metadata = dplyr::rows_upsert(old_metadata, metadata, by = c("ID", "LibNumber"))
  }
  io_write_tsv(df = metadata,
               filename = file.path(project_dir,
                config$filenames$metadata)
  )

  # Recording where these samples live in the permanent, cross-run sample
  # index, so an old sample can always be located later.
  record_sample_directory(metadata = metadata, project_dir = project_dir, 
                          config = config)

  logger::log_info("\n")
  invisible(metadata)
}
