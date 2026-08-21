id_in_kraken_summary = function(metadata,
                                kraken_summary) {
  ind = lapply(seq_len(nrow(metadata)), function(i) 
    which(kraken_summary$SampleID == metadata$ID[i]))
  if (!all(sapply(ind, length) == 1)) {
    i = which(sapply(ind, length) ==0)
    if (length(i) >0)
      stop(paste0(metadata$ID[i], 
                  " has no results in kraken summary file\n"))
    
    i = which(sapply(ind, length) >1)
    if (length(i) >0)
      stop(paste0(metadata$ID[i], "_", metadata$LibNumber[i], 
                  " has more than one result in kraken summary file\n"))
    
  }
  return(kraken_summary[unlist(ind), ])
}

check_taxon = function(level, kraken_summary, cutoff) {
  annotation = kraken_summary[paste("1st", level)]
  good = as.vector(annotation == names(cutoff))
  failed = rep("", length(good))
  failed[!good] = paste0(names(annotation), " annotation is ", annotation[!good,], ".") 
  return(list(good = good, failed = failed))
}

check_percent = function(level, kraken_summary, cutoff) {
  percentage = kraken_summary[paste("1st", level, "percentage of fragments")]
  good = as.vector(percentage >= cutoff[[1]])
  failed = rep("", length(good))
  failed[!good] = paste(names(cutoff), "lower than", cutoff[[1]], "percentage.") 
  return(list(good = good, failed = failed))
}

check_annotations = function(kraken_summary, cutoffs) {
  good = rep(TRUE, nrow(kraken_summary))
  failed = rep("", nrow(kraken_summary))
  for (level in names(cutoffs)) {
    taxonok = check_taxon(level, kraken_summary, cutoffs[[level]])
    percentnok = check_percent(level, kraken_summary, cutoffs[[level]])
    good = good & (taxonok$good & percentnok$good)
    failed = paste(failed, taxonok$failed)
    failed[taxonok$good] = paste(failed[taxonok$good], percentnok$failed[taxonok$good])
  }
  return(list(good = good, failed = failed))
}
