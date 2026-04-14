# Input:
#   1. input_files: a list of pair-end fastq files and/or a directory with pair-end fastq files, 
#   2. input_files_dir: a file with sample s,
#   5. sample_map_file: A file with list of samples
#   7. mtbseq_dir: directory name for the directory inside which to run MTBseq
#   8. multiqc_file: directory name of the FastQC results
#   9. kraken2_file: a file summarizing the results of kraken2
#   
#   10. cutoffs:
#     10a. min_nbase: minimum total number of bases for a sample
#     10b. min_gc: minimum GC content
#     10c. max_gc: maximum GC content
#     10d. Mycobacterium_cutoff: Minimal percentage of reads annotated as genus=Mycobacterium
#     10e. MTBC_cutoff: Minimal percentage of reads annotated as species-complex=Mycobacterium tuberculosis complex
#     10.f Mtb_cutoff: Minimal percentage of reads annotated as species=Mycobacterium tuberculosis

#   11. mode: what to do with samples that do not meet cutoffs. takes one of the 
#      following valies:
#       'all' : include all samples in MTBseq,
#       'good_only' : include only samples that meet criteria for MTBseq,
#       'interactive' : ask the user to choose which samples to include.

#   
# Creating a directory called 'mtbseq_dir' with fastq files and sampleid file

io_prepare_MTBseq <- function(
    input_files = NULL,
    config
) {
  
  paths <- config$paths
  patterns <- config$patterns
  cutoffs <- config$cutoffs
  mode <- config$mode
  
  # --------------------------------------------------
  # 1. Get input files
  # --------------------------------------------------
  
  if (is.null(input_files)) {
    input_files <- list.files(
      paths$input_files_dir,
      full.names = TRUE
    )
  }
  
  input_files <- normalizePath(input_files)
  
  validate_fastq_names(
    input_files,
    patterns$fastq_pattern
  )
  
  validate_fastq_pairs(
    input_files,
    patterns$r1_pattern
  )
  
  # --------------------------------------------------
  # 2. Load metadata
  # --------------------------------------------------
  
  sample_id <- read.delim(paths$sample_map_file)
  multiqc <- read_multiqc(paths$fastqc_dir)
  kraken <- read_kraken(paths$kraken2_file)
  
  # --------------------------------------------------
  # 3. Choose samples
  # --------------------------------------------------
  
  samples2take <- choose_samples_4_MTBseq(
    sample_id = sample_id,
    kraken = kraken,
    multiqc = multiqc,
    cutoffs = cutoffs
  )
  
  samples4mtbseq <- resolve_sample_mode(
    samples2take,
    sample_id,
    mode
  )
  
  # --------------------------------------------------
  # 4. Create symlinks
  # --------------------------------------------------
  
  create_mtbseq_links(
    input_files = input_files,
    samples = samples4mtbseq,
    mtbseq_dir = paths$mtbseq_dir,
    r1_pattern = patterns$r1_pattern
  )
  
  invisible(samples4mtbseq)
}


























io_prepare_MTBseq = function(input_files = NULL, input_files_dir = "trimmed", 
                             sample_map_file = "sampleID", r1_pattern, 
                             pipeline_root, mtbseq_dir, fastqc_dir, min_nbase, 
                             min_gc, max_gc, kraken2_file, Mycobacterium_cutoff, 
                             MTBC_cutoff, Mtb_cutoff) {
  # Getting input files
  if (is.null(input_files))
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
  input_files = normalizePath(x)
  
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
  logger::log_info("Creating a directory called {mtbseq_dir} for the output of this step")
  if (!dir.exists(mtbseq_dir)) dir.create(mtbseq_dir)

  # To mak sure the number of sequences is enough and GC content is as expected
  # We use data from multiqc results
  # Filtering samples with too little sequences by using Fastqc and multiqc results
  multiqc_dir = file.path(fastqc_dir, "multiqc_data")
  if (!dir.exists(multiqc_dir))
    multiqc_dir = file.path(multiqc_dir, "R2", "multiqc_data")
  multiqc_file = file.path(multiqc_dir, "multiqc_general_stats.txt")
  multiqc = read.delim(multiqc_file, check.names = F, stringsAsFactors = F)
  logger::log_info("QC data obtained from {multiqc_file}")
  
  # Using kraken2 results to make sure that the samples we take for MTBseq are 
  # Mycobacterium tuberculosis complex. Otherwise, in the comparative analysis part,
  # many variants are not covered by the sample which is not MTBC. As a result,
  # these variants are filtered out, and the number of variants remaining in the
  # anaylsis is so small that all samples appear to be on the same clustser.
  logger::log_info("Using kraken2 results to make sure that the samples belong to MTBC") 
  if (!file.exists(kraken2_file)) 
    stop(paste("Could not find file", kraken2_file))
  logger::log_info("Reading kraken summary file from {kraken2_file}")
  kraken = read.delim(kraken2_file, check.names = F, stringsAsFactors = F)
  
  source(file.path(pipeline_root, "R", "core", "choose_samples_4_MTBseq.R"))
  
  samples2take = choose_samples_4_MTBseq(sampleid,pipeline_root, kraken, min_nbase, 
                                         min_gc, max_gc, Mycobacterium_cutoff, 
                                         MTBC_cutoff, Mtb_cutoff)
  
  if (sum(!samples2take$good) >0) {
    # Warning about samples that do not meet the criteria for MTBseq
    logger::log_warn("The following samples do not meet the criteria for MTBseq:")
    for (i in which(!samples2take$good)) {
      logger::log_warn("{samples2take$ID[i]}: {samples2take$details[i]}")
    }
    samples4mtbseq = switch(mode,
                        "all" = sampleid, 
                        "good_only" = sampleid[samples2take$good,],
                        "interactive" = {
                          source(file.path(pipeline_root, "R", "core", "ui", "ui_choose_samples.R"))
                          ui_choose_samples.R(samples2take)
                        },
                        stop(paste("Invalid mode", mode))
    )
  } else samples4mtbseq = sampleid
  
  # creating shortcuts to the read fastq files with names suitable for MTBseq
  log_info("creating shortcuts to the read fastq files with names suitable for MTBseq")
  
  # Checking if the input files are symbolic links. If so, we will create a
  # symbolic link to the original files
  file_link = Sys.readlink(inpu)
  file_link[nchar(file_link)>0] = normalizePath(file_link[nchar(file_link)>0])
  # Checking that all input files exist
  x = !(file.exists(input_file)| file.exists(file_link))
  if (any(x)) {
    msg = paste(input_file[x], "file does not exist")
    msg = c(msg, paste(file_link[nchar(file_link)>0 & x], "file does not exist"))
    logger::log_error(msg)
    stop(msg)
  }
  # Identifying R1 and R2 files
  r1 = input_files[grep(r1_pattern, basename(input_files))]
  r2_pattern = gsub("1", "2", r1_pattern)
  r2 = input_files[grep(r2_pattern, basename(input_files))]
  
  for (id in samples2take$ID) {
    id_r1 = r1[grep(paste0("^", id), basename(r1))]
    dest_id_r1 = paste(id, sampleID$LibNumber[samples2take$ID == id], 
                       "R1.fq.gz", sep = "_") # Name of the link file
    dest_id_r1 = file.path(mtbseq_dir, basename(id_r1))
    if (nchar(file_link)[input_files == id_r1] >0)
      id_r1 = file_link[input_files == id_r1]
    logger::log_info(paste("Creatin symbolic link from", id_r1, "to" ,dest_id_r1))
    file.symlink(id_r1, dest_id_r1)
    
    id_r2 = r2[grep(paste0("^", id), basename(r2))]
    dest_id_r2 = gsub("R1.fq.gz", "R2.fq.gz", dest_id_r1)
    if (nchar(file_link)[input_files == id_r2] >0)
      id_r2 = file_link[input_files == id_r2]
    logger::log_info(paste("Creatin symbolic link from", id_r2, "to" ,dest_id_r2))
    file.symlink(id_r2, dest_id_r2)
  }
}
  
  
  
  
  
  
  
  
  
  
  