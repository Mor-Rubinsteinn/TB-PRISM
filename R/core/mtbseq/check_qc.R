#' Flag samples that fail read-quality cutoffs before running MTBseq
#'
#' Checked before MTBseq's alignment/variant-calling steps: samples with too
#' few total bases across their paired reads, or read GC content outside
#' the range typical for MTBC, are likely to give poor results and are
#' flagged. Failure reasons for a sample are combined into one message if
#' it fails both checks.
#'
#' @param metadata Sample metadata with `ID` column.
#' @param qc_stat MultiQC per-fastq-file general statistics table.
#' @param qc_cutoffs Cutoff config with `nbase` (minimum combined R1+R2
#'   base count) and `mingc`/`maxgc` (acceptable GC percent range).
#' @param fastq_patterns Regex patterns identifying fastq filenames, used
#'   (with the `.fq`/`.fastq` suffix stripped) to match `qc_stat` rows back
#'   to samples.
#' @return A list with `good` (logical vector, one per `metadata` row) and
#'   `failed` (character vector of failure explanations, `""` for samples
#'   that passed).
#' @noRd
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