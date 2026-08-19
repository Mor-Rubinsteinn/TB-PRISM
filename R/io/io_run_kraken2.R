# Running Trimmomatic quality trimming
io_run_kraken2 <- function(output_dir, 
                           metadata,
                           kraken_db_path,
                           report_pattern,
                           memory_map=FALSE,
                           nc=NULL) {
  
  threads = get_n_cores(nc)
  ID_string = "\\(*\\[*[A-Za-z0-9-]+\\]*\\+*\\)+" # The string that matches the ID in the output filename pattern
  report_pattern <- 
    report_pattern |>
    stringr::str_replace(ID_string, "ID") |>
    stringr::str_replace("\\$*$", "") |>
    stringr::str_replace("^\\^*", "")
  metadata$report_file = sapply(metadata$ID, function(id)
    file.path(output_dir,
              stringr::str_replace(report_pattern, pattern="ID", replacement = id)))
  
  base_args = c("--db", shQuote(kraken_db_path), "--paired")
  if (length(threads) >0 && threads >1)
    base_args = c(base_args, "--threads", threads)

  for (i in seq_len(nrow(metadata))) {
    r1 = metadata$R1_trimmed[i]
    r2 = metadata$R2_trimmed[i]
    report_file = metadata$report_file[i]

    args = base_args
    if (memory_map)
      args = c(args, "--memory-mapping")
    args = c(args, "--report", shQuote(report_file), shQuote(r1), shQuote(r2))

    # stdout = FALSE discards kraken2's per-read classification output (we
    # only need the --report file), equivalent to the "> /dev/null" this
    # replaced.
    res = io_run_external("kraken2", args, stdout = FALSE, stderr = TRUE)
    if (res$status != 0 & memory_map) {
      logger::log_info("Turning off memory-mapping")
      memory_map = FALSE
      args = c(base_args, "--report", shQuote(report_file), shQuote(r1), shQuote(r2))
      res = io_run_external("kraken2", args, stdout = FALSE, stderr = TRUE)
    }
    if (res$status != 0) {
      io_rm_from_ram(kraken_db_path)
      log_abort(step_name = "Read taxonomy", msg = paste("Command", res$cmd_str, "failed."))
    }
  }
  return(metadata)
}
