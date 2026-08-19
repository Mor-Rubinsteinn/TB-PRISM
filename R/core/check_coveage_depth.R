check_covarege_depth = function(metadata,
                    statistics,
                    min_cover) {
  # 1. Checking if all samples have multiqc results
  statistics = id_in_statistics(metadata,
                              statistics) 
  
  failed = rep("", nrow(metadata))
  cover = as.numeric(statistics$`(Any) Coverage median`)

  # 2. Making sure the number of sequences is enough
  x = cover < min_cover
  if (sum(x) > 0) {
    failed[x] = paste0("Sample ", metadata$ID[x], " median coveage depth is ", 
                       cover[x], ". This is considered a low coverage and ",
                       "this can destroy comparative analysis.")
  }
  names(failed) <- names(x) <- metadata$ID
  return(list(good = !x, failed = failed))
}

id_in_statistics = function(metadata,
                 statistics) {
  ind = lapply(seq_len(nrow(metadata)), function(i)
    which(statistics$SampleID == metadata$ID[i] &
            statistics$LibraryID == metadata$LibNumber[i]))
  if (!all(sapply(ind, length) == 1)) {
    i = which(sapply(ind, length) ==0)
    if (length(i) >0)
      stop(paste0(metadata$ID[i], "_", metadata$LibNumber[i],
                  " has no results in MTBseq statstistics file\n"))
    
    i = which(sapply(ind, length) >1)
    if (length(i) >0)
      stop(paste0(metadata$ID[i], "_", metadata$LibNumber[i],
                  " has too many results in MTBseq general statstistics file\n"))
  }
  return(statistics[unlist(ind), ])
} 
