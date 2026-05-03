check_qc = function(metadata,
                    qc_stat,
                    qc_cutoffs,
                    fastq_patterns) {
  # 1. Checking if all samples have multiqc results
  logger::log_info("Checking if all samples have multiqc results")
  qc_metadata = id_in_qc_stat(metadata,
                              qc_stat,
                              patterns = sub("\\.(fq|fastq)(\\.gz)", "", 
                                             fastq_patterns, fixed = TRUE)) 
  
  failed = rep("", nrow(metadata))

  # 2. Making sure the number of sequences is enough
  logger::log_info(paste("Marking samples that with less than", qc_cutoffs$nbase, "bases"))
  good = enough_bases(qc_stat, qc_metadata, qc_cutoffs$nbase)
  failed[!good] = paste("Less than", qc_cutoffs$nbase, "bases.")
  
  # 2. Making sure the GC content is typical MTBC
  x = gc_in_range(qc_stat, qc_metadata, qc_cutoffs$mingc, qc_cutoffs$maxgc)
  good = good & x ==0 
  failed[x >0] = paste0(failed[x>0], " GC content higher than ", qc_cutoffs$maxgc, ".")
  failed[x <0] = paste0(failed[x<0], " GC content lower than ", qc_cutoffs$mingc, ".")
  failed = sub("^ +", "", failed)
  return(list(good = good, failed = failed))
}