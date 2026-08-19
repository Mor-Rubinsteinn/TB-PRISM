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
  
  cmd = paste("kraken2 --db", shQuote(kraken_db_path))
  if (memory_map)
    cmd = paste(cmd,  "--memory-mapping")
  cmd = paste(cmd, "--paired r1 r2")
  if (length(threads) >0 && threads >1)
    cmd = paste(cmd, "--threads", threads)
  cmd = paste(cmd, "--report report_file > /dev/null")
  for (i in seq_len(nrow(metadata))) {
    r1 = metadata$R1_trimmed[i]
    r2 = metadata$R2_trimmed[i]
    report_file = metadata$report_file[i]
    cmdi <- cmd |>
      stringr::str_replace("r1", shQuote(r1)) |>
      stringr::str_replace("r2", shQuote(r2)) |>
      stringr::str_replace("report_file", shQuote(report_file))
    logger::log_info(cmdi)
    x = system(cmdi)
    if (x !=0 & memory_map) {
      logger::log_info("Turning off memory-mapping")
      memory_map = FALSE
      cmd <- cmd |> stringr::str_replace("--memory-mapping", "")
      cmdi <- cmdi |> stringr::str_replace("--memory-mapping", "")
      logger::log_info(cmdi)
      x = system(cmdi)
    } 
    if (x != 0) {
      io_rm_from_ram(kraken_db_path)
      log_abort(step_name = "Read taxonomy", msg = paste("Command", cmdi, "failed."))
      
    }
  }
  return(metadata)
}
