# Running Trimmomatic quality trimming
io_run_trimmomatic <- function(input_files, 
                               output_dir, 
                               sample_info,
                               trim_param, 
                               nc=NULL) {
  
  # Basic trimmomatic pair end command
  cmd = paste0("TrimmomaticPE R1 R2 -baseout ", output_dir, "/samplename_libnum.fq.gz")
  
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
  nc = suppressWarnings(as.integer(nc))
  if (is.numeric(nc) && nc>0)
    cmd = gsub("TrimmomaticPE", paste("TrimmomaticPE -threads", nc), cmd)

  for (i in seq_len(nrow(sample_info))) {
    r1 = sample_info$R1_original_path[i]
    r2 = sample_info$R2_original_path[i]
    cmdi = gsub(" R1 ", paste0(" ", r1, " "), cmd)
    cmdi = gsub(" R2 ", paste0(" ", r2, " "), cmdi)
    cmdi = gsub("samplename_libnum", 
                paste(sample_info$ID[i], sample_info$LibNumber[i], sep ="_"), cmdi)
    system(cmdi)
  }
  invisible(cmd)
}


