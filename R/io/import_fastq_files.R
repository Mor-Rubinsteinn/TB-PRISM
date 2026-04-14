# Getting a list of fastq files and/or directories with fastq files, 
# and copying or creating symbolic links to destination directory
io_import_fastq_files <- function(input_files, 
                                  mode = "link",
                                  sample_map_file, 
                                  patterns) {
  
  dirs = input_files[dir.exists(input_files)]
  input_files = input_files[!dir.exists(input_files)]
  
  # Checking that the files names follow the expected pattern
  input_files = input_files[sapply(basename(input_files), 
                                   check_file_type, patterns = patterns$fastq_patterns)]
  
  
  # Getting all fastq files inside of directories given in the input
  for (d in dirs) {
    files = list.files(d, full.names = T)
    files = files[sapply(basename(files), check_file_type, patterns = patterns$fastq_patterns)]
    input_files = c(input_files, files)
  }
  
  
  # Checking that all files names are unique
  filenames = basename(input_files)
  if (any(duplicated(filenames))) {
    dupname = unique(filenames[duplicated(filenames)])
    stop(paste(c("These files appear more than once:",
                 dupname), collapse = "\n"))
  }
  
  # Creating filenames with a uniform pattern, that are recognized by downstream functions/analyses
  new_filenames = fastq_uniformat(input_files, patterns = patterns)
  
  # Checking that all converted file names are unique
  if (any(duplicated(new_filenames))) {
   m = "These files match the same pattern:"
    for (x in dupname) {
      dupfiles = input_files[filenames == x]
      m = paste(m, paste(dupfiles, collapse = ", "), sep = "\n")
    }
    stop(m)
  }
  
  # Writing a file with sample ids, library numbers and file information to sample_map_file
  sample_info = get_sample_info(input_files, patterns$fastq_patterns)
  write.table(sample_info, file = "sample_info.tab")
  
  if (!dir.exists(fastq_dirname)) dir.create(fastq_dirname)
  new_filenames <- file.path(fastq_dirname, new_filenames)
  
  
  switch(mode, 
         "copy" = {
            for (i in seq_len(length(input_files)))
              file.copy(input_files[i], new_filenames[i])
            },
         "symlink" = {
           for (i in seq_len(length(input_files)))
             file.symlink(input_files[i], new_filenames[i])
         }, 
         stop(paste("Invalid mode", mode))
         )

  new_filenames
}


