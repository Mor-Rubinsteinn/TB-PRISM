# Running Trimmomatic quality trimming
io_run_trimmomatic <- function(input_files, 
                               output_dir, 
                               sample_info,
                               trim_param, 
                               n_cores=NULL, 
                               step_name = "Trimmomatic quality trimming") {
  
  sample_info = sample_info[sample_info$R1_raw_file %in% input_files &
                              sample_info$R2_raw_file %in% input_files,]
  input_files = input_files[input_files %in% sample_info$R1_raw_file |
                              input_files %in% sample_info$R2_original_path]
  
  if (nrow(sample_info) ==0 | length(input_files == 0))
    return(invisible(NULL))
  
  # Basic trimmomatic pair end command
  cmd = paste0("TrimmomaticPE R1 R2 -baseout ", shQuote(output_dir), "/samplename_libnum.fq.gz")
  
  # Trimming parameters
  sw_length = "SLIDINGWINDOW_Window_length"
  sw_qc = "SLIDINGWINDOW_quality_cutoff"
  if (all(c(sw_length, sw_qc) %in% names(trim_param))) {
    cmd = paste0(cmd, " SLIDINGWINDOW:", trim_param[sw_length], ":", trim_param[sw_qc])
  }
  trim_param = trim_param[setdiff(names(trim_param), c(sw_length, sw_qc))]
  for (param in names(trim_param)) {
    cmd = paste0(cmd, " ", param, ":", trim_param[[param]])
  }
  n_cores = suppressWarnings(as.integer(n_cores))
  if (is.numeric(n_cores) && n_cores>0)
    cmd = gsub("TrimmomaticPE", paste("TrimmomaticPE -threads", n_cores), cmd)
  

  for (i in seq_len(nrow(sample_info))) {
    r1 = sample_info$R1_raw_file[i]
    r2 = sample_info$R2_raw_file[i]
    cmdi = gsub(" R1 ", paste0(" ", shQuote(r1), " "), cmd)
    cmdi = gsub(" R2 ", paste0(" ", shQuote(r2), " "), cmdi)
    cmdi = gsub("samplename_libnum", 
                paste(sample_info$ID[i], sample_info$LibNumber[i], sep ="_"), cmdi)
    
    logger::log_info(cmdi)
    x = tryCatch(system(cmdi))
    if (x !=0)
      log_abort(step_name = step_name, msg = paste("command failed:\n", cmdi))
  }
  invisible(cmd)
}


