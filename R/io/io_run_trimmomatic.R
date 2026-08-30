# Running Trimmomatic quality trimming
io_run_trimmomatic <- function(input_files, 
                               output_dir, 
                               sample_info,
                               trim_param, 
                               n_cores=NULL, 
                               step_name = "Trimmomatic quality trimming") {
  
  sample_info$R1_raw_file = normalizePath(sample_info$R1_raw_file)
  sample_info$R2_raw_file = normalizePath(sample_info$R2_raw_file)
  input_files = normalizePath(input_files)
  sample_info = sample_info[sample_info$R1_raw_file %in% input_files &
                              sample_info$R2_raw_file %in% input_files,]
  input_files = input_files[input_files %in% sample_info$R1_raw_file |
                              input_files %in% sample_info$R2_raw_file]
  
  if (nrow(sample_info) ==0 | length(input_files) == 0)
    return(invisible(NULL))
  
  # Trimming step parameters, shared across all samples (SLIDINGWINDOW is
  # merged from its two separate config entries into Trimmomatic's own
  # SLIDINGWINDOW:length:quality syntax).
  sw_length = "SLIDINGWINDOW_Window_length"
  sw_qc = "SLIDINGWINDOW_quality_cutoff"
  trim_steps = character()
  if (all(c(sw_length, sw_qc) %in% names(trim_param))) {
    trim_steps = c(trim_steps,
                   paste0("SLIDINGWINDOW:", trim_param[[sw_length]], ":", trim_param[[sw_qc]]))
  }
  remaining_param = trim_param[setdiff(names(trim_param), c(sw_length, sw_qc))]
  for (param in names(remaining_param))
    trim_steps = c(trim_steps, paste0(param, ":", remaining_param[[param]]))

  n_cores = suppressWarnings(as.integer(n_cores))
  base_args = character()
  if (is.numeric(n_cores) && n_cores>0)
    base_args = c(base_args, "-threads", n_cores)

  for (i in seq_len(nrow(sample_info))) {
    r1 = sample_info$R1_raw_file[i]
    r2 = sample_info$R2_raw_file[i]
    stem = paste0(sample_info$ID[i], "_", sample_info$LibNumber[i])
    suffixes = c("_1P", "_1U", "_2P", "_2U")
    final_files = file.path(output_dir, paste0(stem, suffixes, ".fq.gz"))

    # Running Trimmomatic against a temp baseout stem and renaming its
    # four output files into place only once it has actually finished -
    # step_quality_trim()'s "already trimmed" check only verifies that
    # these files *exist*, not that they're complete, so a process kill
    # mid-run leaving a truncated file directly at the final path would
    # be silently treated as done and never regenerated (a real,
    # confirmed occurrence: MTBseq crashed on 13TBS0925 in the
    # 2026-08-30 run because its trimmed files were exactly this kind of
    # truncated leftover).
    tmp_stem = paste0(stem, ".tmp")
    tmp_baseout = file.path(output_dir, paste0(tmp_stem, ".fq.gz"))
    tmp_files = file.path(output_dir, paste0(tmp_stem, suffixes, ".fq.gz"))

    args = c(base_args, shQuote(r1), shQuote(r2), "-baseout", shQuote(tmp_baseout), trim_steps)

    res = io_run_external("TrimmomaticPE", args)
    if (res$status != 0) {
      unlink(tmp_files)
      log_abort(step_name = step_name, msg = paste("command failed:\n", res$cmd_str))
    }

    for (j in seq_along(tmp_files))
      file.rename(tmp_files[j], final_files[j])
  }
  invisible(NULL)
}


