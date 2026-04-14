# Input:
#   1. input_files: a list of pair-end fastq files and/or a directory with pair-end fastq files, 
#   2. input_files_dir: a file with sample s,
#   3. kraken_database_path: location of kraken database,
#   4. taxonomy_dirname: The name of directory to keep kraken results in
#   5. kraken_summary_file: The name of file to write the summary of the results in 
#   6. rampath: a path to RAM 
#   7. parameters for the summary: 
#     7a. taxonnames: taxonomic levels to include in the summary
#     7b. taxonsymbols: symbols taxonomic levels to include in the summary
#     7c. n_highest: How many top results for each taxonomic level.
#   8. fastq_pattern: expected pattern of fastqfile names
#   9. r1_pattern: expected pattern of R1 fastqfile names
#   10. use_mmap: a logical variable. if possible, copy kraken database to RAM to save time
#   11. threads: the number of threads to use or getting the maximum possible threads
#   12. sample_map_file: A file with list of samples
#   13: pipeline_root: were this pipeline is installed
#   
#   
# running kraken2 on each sample. creating the following files
#   1. Kraken report for each sample, 
#   2. A summary file with the top results for each sample.
# In addition, updating a table summarizing the top results for all samples from all 
# samples so far

io_kraken_read_taxonomy = function(input_files = NULL, input_files_dir = "trimmed", 
                           sample_map_file = "sampleID", kraken_database_path,
                           taxonomy_dirname, taxonnames, taxonsymbols, n_highest, 
                           kraken_summary_file, fastq_pattern, r1_pattern, 
                           pipeline_root, use_mmap, threads, 
                           rampath) {
  # Getting input files
  if (!is.null(input_files))
    input_files = list.files(input_files_dir, full.names = T)
 
  source(file.path(pipeline_root, "R", "core", "helper_functions", "fastq_helpers.R"))
  # Checking that the files names follow the expected pattern
  x = input_files[grep(fastq_pattern, input_files)]
  if (length(setdiff(input_files, x)) >0) {
    m = paste(c("The following file names don't match the expected pattern:", 
                setdiff(input_files, x)), collapse= "\n")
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

  sampleid = read.delim(sample_map_file)
  # Checking that the files match the sampleid table
  errormsg = sampleid_match_fastqfiles(sampleid, input_files, r1_pattern)
  if (length(errormsg) >0) {
    if (nchar(errormsg) >0) {
      logger::log_error(errormsg)
      stop(errormsg)
    }
  }
  
  logger::log_info(paste(c("Running kraken2 on", input_files, collapse= "\n")))

  logger::log_info("Creating a directory called {taxonomy_dirname} for the output of this step")
  if (!dir.exists(taxonomy_dirname)) dir.create(taxonomy_dirname)
  
  # Getting the number of threads
  if (threads == "ncpu") {
    x = system("lscpu", intern = T)
    x = x[grep("^CPU\\(s\\):", x)]
    x = gsub("CPU\\(s\\): *", "", x)
    nthreads = as.integer(x)
  } else {
    nthreads = threads
  }
  if (is.na(nthreads) || nthreads <1) 
    stop(paste("Invalid threads argument", threads))
  
  # Template of the kraken2 command to run on each sample
  cmd_paired = paste("kraken2 --db", kraken_database_path, 
                     "--paired r1 r2 --threads", threads, "--report", 
                     file.path(taxonomy_dirname, "id_report.tab"), ">", 
                     file.path(taxonomy_dirname, "id_by_read.tab"))
  
  v = system("kraken2 -version", intern = T)
  logger::log_info(paste0("Tool:\t", v[1]))
  
  source(file.path(pipeline_root, "R", "core", "helper_functions", "kraken2_helpers.R"))
  if (length(r1) >0 & use_mmap) {
    # Loading kraken database. The '--use_mmap' option allows loading the database 
    # once for all samples. This saves time by not loading the database for each 
    # sample again and again.
    # If we have enough RAM (larger than kraken DB size), we can copy our DB 
    # into /dev/shm/ and run kraken2 with --memory-mapping
    
    # Copying the database to ram:
    use_mmap = db2ram(kraken_database_path, rampath)
    # If successful, adding the --memory-mapping option to the kraken2 command
    if (use_mmap) cmd_paired = paste(cmd_paired, "--memory-mapping")
    
  }
  all_r1 = input_files[grep(r1_pattern, basename(r1))]
  all_r2 = setdiff(input_files, all_r1)
  # Running kraken2 on all the samples
  for (id in sampleid$ID) {
    # Run kraken
    logger::log_info("Running kraken2 on {id}")
    r1 = all_r1[grep(id, all_r1)]
    r2 = all_r2[grep(id, all_r2)]
    x = run_kraken(id, r1, r2, cmd_paired) # Running kraken
    if (!x) {
      m = paste("kraken2 failed for id")
      logger::log_error(m)
      stop(m)
    } 
    # Delete the file that specifies the taxon for each read
    by_read_file = file.path(taxonomy_dirname, paste0(id, "_by_read.tab"))
    delete_by_read_file(by_read_file)
  }
  
  # Removing kraken database from RAM
  logger::log_info("Removing kraken database from RAM")
  if (use_mmap)
    rmdbfromram = function(kraken_database_path)
  
  # Creating a table of top taxons identified in each sample:
  logger::log_info("Creating a table of top taxons identified in each sample")
  top_taxon_table = lapply(sampleid$SampleID, function(id) {
    id_report_file = file.path(taxonomy_dirname, paste0(id, "_report.tab"))
    if (!file.exists(id_report_file)){
      logger::log_error("File {id_report_file} does not exist")
      stop(paste("File", id_report_file, "does not exist"))
    } else {
      id_report = scan(id_report_file, what = "", sep="\n", quiet = T)
      top4id = sample_summary(id_report, taxonnames, taxonsymbols, n_highest)
    }
    return(top4id)
  }
  top_taxon_table = do.call("rbind", top_taxon_table)
  top_taxon_table = data.frame(SampleIDSampleID = sampleid$ID, top_taxon_table)
  # Writing the table summarizing top taxons identified in each sample
  top_taxon_table_file = file.path(taxonomy_dirname, kraken_summary_file)
  logger::log_info("Writing the table of top taxons to {top_taxon_table_file}")
  write.table(x = top_taxon_table, file = top_taxon_table_file, append = F, 
              quote = F, sep = "\t", row.names = F)
}






