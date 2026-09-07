fastq_file_ok = function(fastqfile) {
  # Quick check:
  ok <- tryCatch({
      # FastqSampler reads a chunk of the file; set n to a large number or 
      # read the whole file to thoroughly check for mid-file or end-of-file corruption
      sampler <- ShortRead::FastqSampler(fastqfile, n = 1e5) 
      nreads = sapply(attributes(ShortRead::yield(sampler))[1:3], length)
      return(all(nreads > 0) & all(nreads == nreads[1]))
    }, error = function(e) {
      logger::log_warn(paste("Error detected in FASTQ file structure: ", e$message))
      return(FALSE) # Error caught; file is corrupted
    })
  if (!ok) return(FALSE)
  
  # Thorough check:
  file_status <- tryCatch({
    qa_summary <- ShortRead::qa(fastqfile, type = "fastq")
    return(attr(qa_summary, ".srlist")$readCounts$read > 0)
  }, error = function(e) {
    logger::log_warn(paste("Corrupted or malformed file:", e$message))
    return(FALSE)
  })
  return(file_status)
  
}