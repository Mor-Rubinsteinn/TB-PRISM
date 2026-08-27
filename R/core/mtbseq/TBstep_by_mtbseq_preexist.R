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



sample_tbstep = function(metadata,
                         mtbseq_steps,
                         mtbseq_dir
                         ) {
  
  ID_Lib = paste(metadata$ID, metadata$LibNumber, sep = "_")
  mtbseq_steps = mtbseq_steps[mtbseq_steps$TBstep != "TBfull", ]
  
  i = min(which(mtbseq_steps$comperative_analysis == "input"))

  tbsteps = lapply(ID_Lib, function(id)
    TBstep_by_mtbseq_preexist(mtbseq_dir, ids = id, 
                              mtbseq_steps = mtbseq_steps[i:nrow(mtbseq_steps),]))
  no_postab = sapply(tbsteps, function(x) length(x)>0 & "TBlist" %in% x)
  tbsteps[no_postab] = lapply(ID_Lib[no_postab], function(id)
    TBstep_by_mtbseq_preexist(mtbseq_dir, ids = id, 
                              mtbseq_steps = mtbseq_steps))
  TBcomplete = sapply(tbsteps, function(x) 
    all(x %in% mtbseq_steps$TBstep[mtbseq_steps$comperative_analysis == "output"]))
  
  TBstep = TBstep_by_mtbseq_preexist(mtbseq_dir, ids = ID_Lib[!TBcomplete], 
                                     mtbseq_steps = mtbseq_steps)
  return(list(TBstep = TBstep, TBcomplete = TBcomplete))
}
