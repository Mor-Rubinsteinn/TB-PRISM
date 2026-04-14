# Getting a list of fastq files and/or directories with fastq files, 
# and copying or creating symbolic links to destination directory
io_import_fastq_files <- function(input_files, fastq_dirname="fastqfiles", mode = "link", 
                    pipeline_root, fastq_pattern, r1_pattern, pairend_pattern, 
                    r1_dest_pattern, sample_map_file) {
  d = input_files[dir.exists(input_files)]
  input_files = input_files[!dir.exists(input_files)]
  
  # Getting all fastq files inside of directories given in the input
  if (length(d) > 0) {
    source(file.path(pipeline_root, "R", "core", "fastq_in_dir.R"))
    logger::log_info(paste("Getting all fastq files inside", d))
    input_files = c(input_files, 
            unlist(lapply(d, fastqfiles_in_dir, fastq_pattern=fastq_pattern)))
  }
  m = paste(c("These files will be included in the analysis", input_files), collapse = "\n")
  logger::log_info(m)
  # input_files = normalizePath(input_files)
  # 
  source(file.path(pipeline_root, "R", "core", "helper_functions", "fastq_helpers.R"))
  
  # Checking that the files names follow the expected pattern
  logger::log_info("Checking that the files names follow the expected pattern")
  m = check_file_names(input_files, fastq_pattern, pairend_pattern)
  if (length(m) >0)
    if(nchar(m) > 0) {
      logger::log_error(m)
      stop(m)
    }
  # Checking that the files have pairends
  m = check_fastq_pairs(input_files, r1_pattern)
  if (length(m) >0)
    if (nchar(m) > 0) {
      logger::log_error(m)
      stop(m)
    }
  
  # Checking that all files names are unique
  filenames = basename(input_files)
  if (any(duplicated(filenames))) {
    dupname = unique(filenames[duplicated(filenames)])
    m = "These files appear more than once:"
    for (x in dupname) {
      dupfiles = input_files[filenames == x]
      m = paste(c(m, dupfiles, "\n"), collapse = "\n")
    }
    logger::log_error(m)
    stop(m)
  }
  
  # Creating filenames with a uniform pattern, that are recognized by downstream functions/analyses
  logger::log_info("Creating uniform filenames, with suitible pattern for the pipeline")
  dest_files = dest_name(filenames, r1_pattern, r1_dest_pattern)
  
  # Checking that all the original file names were successfuly converted to the 
  # uniform pattern
  x = nchar(dest_files) == 0
  if (any(x)) {
    m = paste(c("Could not create a suitible fastq filename for", 
                input_files[x]), sep = "\n")
    logger::log_error(m)
    stop(m)
  }
  
  # Checking that all converted file names are unique
  if (any(duplicated(dest_files))) {
    dupname = unique(dest_files[duplicated(dest_files)])
    m = "These files match the same patter:"
    for (x in dupname) {
      dupfiles = input_files[filenames == x]
      m = paste(c(m, dupfiles, "\n"), collapse = "\n")
    }
    logger::log_error(m)
    stop(m)
  }
  
  # Writing a file with sample ids and library numbers to sample_map_file
  logger::log_info(paste("Writing sample ids and library numbers to", sample_map_file))
  r1_dest_files = dest_files[grep(r1_dest_pattern, dest_files)]
  sample_id_table = lapply(r1_dest_files, get_sample_id_lib, pattern = r1_dest_pattern)
  sample_id_table = do.call("rbind", sample_id_table)
  write.table(sample_id_table, file = sample_map_file, append = F, quote = F, 
              sep = "\t", row.names = F)
  
  if (!dir.exists(fastq_dirname)) dir.create(fastq_dirname)
  dest_files <- file.path(fastq_dirname, dest_files)
  
  if (mode == "copy") {
    for (i in 1:length(input_files)) {
      logger::log_info(paste("Copying", input_files[i], "to", dest_files[i]))
      file.copy(input_files[i], dest_files[i])
    }
  } else if (mode == "symlink") {
    for (i in 1:length(input_files)) {
      logger::log_info(paste("Creatin symbolic link from", input_files[i], "to", dest_files[i]))
      file.symlink(input_files[i], dest_files[i])
    }
  } else {
    logger::log_error("Unknown import mode")
    stop("Unknown import mode")
  }
  dest_files
}


