TBstep_by_mtbseq_preexist = function(mtbseq_dir, 
                                     ids, 
                                     ca_dir_file
) {
  ca_dir_file$file_pattern <- ca_dir_file$file_pattern |>
    stringr::str_replace("<sampleid>_<lib>", ".*_.*") |>
    stringr::str_replace("<nsamples>", as.character(length(ids))) |>
    stringr::str_replace("<project>", ".*")
  for (i in which(nchar(ca_dir_file$TBstep)>0)) {
    if (ca_dir_file$comperative_analysis[i] == "output") {
      preexist = io_check_preexist(dir = file.path(mtbseq_dir, ca_dir_file$dir[i]), 
                                   sampleids = ca_dir_file$file_pattern[i] , 
                                   filename_pattern = ca_dir_file$file_pattern[i] 
      )
      if (length(preexist) < 1) {
        return(ca_dir_file$rerun_TBstep[i])
      }
    } else {
      preexist = io_check_preexist(dir = file.path(mtbseq_dir, ca_dir_file$dir[i]), 
                                   sampleids =ids, 
                                   filename_pattern = ca_dir_file$file_pattern[i] 
                                   )
      if (!all(ids %in% preexist)) {
        return(ca_dir_file$rerun_TBstep[i])
      }
      
    }
  }
  return(NULL)
}