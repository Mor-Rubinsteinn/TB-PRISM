#' Match each sample in metadata to its R1/R2 rows in a MultiQC report
#'
#' Parses `qc_stat$Sample` filenames into sample ID/library number (see
#' `get_sample_info()`), matches each `metadata` row to its parsed entry by
#' `ID`+`LibNumber`, and requires exactly one match per sample (erroring,
#' naming the sample/library, otherwise). Also requires that every matched
#' entry actually has both an R1 and an R2 original path recorded -
#' [check_qc()]/[check_nseq()] downstream assume paired-end data is
#' present.
#'
#' @param metadata Sample metadata with `ID`, `LibNumber` columns.
#' @param qc_stat MultiQC general statistics table with a `Sample` column
#'   (fastq filenames).
#' @param patterns Regex patterns used to parse `qc_stat$Sample` filenames
#'   into ID/library/read-pair info.
#' @return The parsed sample-info table, subset/reordered to exactly one
#'   row per `metadata` row.
#' @noRd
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

#' Check each sample's combined R1+R2 base count against a cutoff
#'
#' @param qc_stat MultiQC general statistics table with
#'   `` `FastQC_mqc-generalstats-fastqc-total_sequences` ``,
#'   `` `FastQC_mqc-generalstats-fastqc-avg_sequence_length` ``, and
#'   `Sample` columns.
#' @param qc_metadata Parsed sample info (from [id_in_qc_stat()]) with
#'   `R1_original_path`/`R2_original_path` columns identifying each
#'   sample's rows in `qc_stat`.
#' @param min_nbase Minimum acceptable combined base count.
#' @return A logical vector, one per `qc_metadata` row.
#' @noRd
enough_bases = function(qc_stat, qc_metadata, min_nbase) {
  nbase = qc_stat$`FastQC_mqc-generalstats-fastqc-total_sequences` *
    qc_stat$`FastQC_mqc-generalstats-fastqc-avg_sequence_length`
  r1_nbase = sapply(qc_metadata$R1_original_path, function(x)
    nbase[qc_stat$Sample == x])
  r2_nbase = sapply(qc_metadata$R2_original_path, function(x)
    nbase[qc_stat$Sample == x])
  return(r1_nbase + r2_nbase >= as.numeric(min_nbase))
}

#' Check each sample's average R1/R2 GC content against a range, signed
#'
#' Unlike a plain pass/fail, this signals *which* direction a failure went
#' (needed so [check_qc()] can report an "above max" vs. "below min"
#' message).
#'
#' @param qc_stat MultiQC general statistics table with
#'   `` `FastQC_mqc-generalstats-fastqc-percent_gc` `` and `Sample` columns.
#' @param qc_metadata Parsed sample info (from [id_in_qc_stat()]) with
#'   `R1_original_path`/`R2_original_path` columns identifying each
#'   sample's rows in `qc_stat`.
#' @param mingc Minimum acceptable GC percent.
#' @param maxgc Maximum acceptable GC percent.
#' @return An integer vector, one per `qc_metadata` row: `1` if above
#'   `maxgc`, `-1` if below `mingc`, `0` if within range.
#' @noRd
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
