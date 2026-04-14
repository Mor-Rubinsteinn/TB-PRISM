
# Checkig the multiqc report to see that samples have enough bases
check_nseq = function(multiqc, min_nbase) {
  nbase = multiqc$`FastQC_mqc-generalstats-fastqc-total_sequences` * 
    multiqc$`FastQC_mqc-generalstats-fastqc-avg_sequence_length`
  nbase = tapply(nbase, multiqc$Sample, min)
  return(nbase >= min_nbase)  
}

# Checkig the multiqc report to see that samples have expected GC content
check_gc = function(multiqc, min_gc, max_gc) {
  gc = multiqc$`FastQC_mqc-generalstats-fastqc-percent_gc`
  gc = tapply(gc, multiqc$Sample, mean)
  return(gc >= min_gc & gc <= max_gc)
}

taxonomy_name = function(kraken, level) {
  colname = paste("Most abundant", level)
  if (!colname %in% names(kraken))
    stop(paste("kraken2 summary file is missing", colname, "column"))
  return(kraken[[colname]])
}

check_taxonomy_name = function(kraken, level, taxon) {
  colname = paste("Most abundant", level)
  if (!colname %in% names(kraken))
    stop(paste("kraken2 summary file is missing", colname, "column"))
  return(kraken[[colname]] == taxon)
}

bad_taxonomy_name_flag = function(level, taxon) {
  paste0("Most abundant ", level, " is ", taxon, ".")
}

taxonomy_ratio = function(kraken, level) {
  colname = paste("1st", level, "Percentage of fragments")
  if (!colname %in% names(kraken))
    stop(paste("kraken2 summary file is missing", colname, "column"))
  return(kraken[[colname]])
}

check_taxonomy_ratio = function(kraken, level, cutoff) {
  return(taxonomy_ratio(kraken, level) >= cutoff)
}

bad_taxonomy_ratio_flag = function(taxon, cutoff) {
  paste0(taxon, " is less than ", cutoff, "% of reads.")
}

