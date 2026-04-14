TBstep_by_mtbseq_preexist = function(mtbseq_dir, 
                                     ids, 
                                     mtbseq_steps
) {
  for (i in grep("sampleid", mtbseq_steps$file_pattern)) {
    file_pattern = mtbseq_steps$file_pattern[i] |>
      stringr::str_replace("<sampleid>_<lib>", ".*_.*")
    preexist = io_check_preexist(dir = file.path(mtbseq_dir, mtbseq_steps$dir[i]), 
                                 sampleids = ids,  
                                 filename_pattern = file_pattern)
    if (!all(ids %in% preexist)) {
      return(mtbseq_steps$TBstep[i])
    }
  }
  for (i in grep("sampleid", mtbseq_steps$file_pattern, invert = TRUE)) {
    file_pattern <- mtbseq_steps$file_pattern[i] |>
      stringr::str_replace("<nsamples>", as.character(length(ids))) |>
      stringr::str_replace("<project>", ".*")
    preexist = io_check_preexist(dir = file.path(mtbseq_dir, mtbseq_steps$dir[i]), 
                                 sampleids = file_pattern, 
                                 filename_pattern = file_pattern) 
    if (length(preexist) < 1) {
      return(mtbseq_steps$TBstep[i])
    }
  }
  return(NULL)
}