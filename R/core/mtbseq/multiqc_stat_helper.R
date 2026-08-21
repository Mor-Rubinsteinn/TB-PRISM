id_in_qc_stat = function(metadata,
                         qc_stat,
                         patterns) {
  qc_metadata = get_sample_info(qc_stat$Sample, patterns) 
  ind = lapply(seq_len(nrow(metadata)), function(i) 
    which(qc_metadata$ID == metadata$ID[i] &
            qc_metadata$LibNumber == metadata$LibNumber[i]))
  if (!all(sapply(ind, length) == 1)) {
    i = which(sapply(ind, length) ==0)
    if (length(i) >0)
      stop(paste0(metadata$ID[i], "_", metadata$LibNumber[i], 
                  " has no results in multiqc general statstistics file\n"))
    
    i = which(sapply(ind, length) >1)
    if (length(i) >0)
      stop(paste0(metadata$ID[i], "_", metadata$LibNumber[i], 
                  " has too many results in multiqc general statstistics file\n"))
    
  }
  if (any(nchar(qc_metadata$R1_original_path) ==0)) {
    i = which(nchar(qc_metadata$R1_original_path) ==0)
    stop(paste0(qc_metadata$ID[i], "_", qc_metadata$LibNumber[i], 
                " has no R1 results in multiqc general statstistics file\n"))
  }
  if (any(nchar(qc_metadata$R2_original_path) ==0)) {
    i = which(nchar(qc_metadata$R2_original_path) ==0)
    stop(paste0(qc_metadata$ID[i], "_", qc_metadata$LibNumber[i], 
                " has no R2 results in multiqc general statstistics file\n"))
  }
  return(qc_metadata[unlist(ind), ])
}

enough_bases = function(qc_stat, qc_metadata, min_nbase) {
  nbase = qc_stat$`FastQC_mqc-generalstats-fastqc-total_sequences` *
    qc_stat$`FastQC_mqc-generalstats-fastqc-avg_sequence_length`
  r1_nbase = sapply(qc_metadata$R1_original_path, function(x)
    nbase[qc_stat$Sample == x])
  r2_nbase = sapply(qc_metadata$R2_original_path, function(x)
    nbase[qc_stat$Sample == x])
  return(r1_nbase + r2_nbase >= as.numeric(min_nbase))
}

gc_in_range = function(qc_stat, qc_metadata, mingc, maxgc) {
  gc = qc_stat$`FastQC_mqc-generalstats-fastqc-percent_gc`
  gc_r1 = sapply(qc_metadata$R1_original_path, function(x)
    gc[qc_stat$Sample == x])
  gc_r2 = sapply(qc_metadata$R2_original_path, function(x)
    gc[qc_stat$Sample == x])
  gc = (gc_r1 + gc_r2)/2
  x = rep(0, length(gc))
  x[gc > maxgc] = 1
  x[gc < mingc] = -1
  return(x)
}
