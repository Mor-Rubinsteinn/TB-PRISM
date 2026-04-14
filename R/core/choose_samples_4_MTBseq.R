# Determine which samples meet the criteria for MTBseq:


# Input:
#   1. sampleid: A table with IDs of samples
#   3. multiqc: a table summarizing FastQC results
#   4. kraken: a table summarizing kraken2 results
#   
#   5. cutoffs:
#     5a. min_nbase: minimum total number of bases for a sample
#     5b. min_gc: minimum GC content
#     5c. max_gc: maximum GC content
#     5d. Mycobacterium_cutoff: Minimal percentage of reads annotated as genus=Mycobacterium
#     5e. MTBC_cutoff: Minimal percentage of reads annotated as species-complex=Mycobacterium tuberculosis complex
#     5.f Mtb_cutoff: Minimal percentage of reads annotated as species=Mycobacterium tuberculosis

#   
# Returning a table with the following columns:
#   ID: sample ID
#   good: a logical vector specifying which samples meet criteria
#   details: For samples which are not 'good' specifying why they failed.



choose_samples_4_MTBseq <- function(
    sample_id,
    multiqc,
    kraken,
    cutoffs
) {
  # --------------------------------------------------
  # Validate inputs
  # --------------------------------------------------
  
  multiqc <- order_by_sampleid(multiqc, 1, sample_id, ntimes = 2)
  if (is.null(multiqc)) {
    stop("Sample names in multiqc table do not match sample_id.")
  }
  
  kraken <- order_by_sampleid(kraken, 1, sample_id, ntimes = 1)
  if (is.null(kraken)) {
    stop("Sample names in kraken table do not match sample_id.")
  }
  
  # --------------------------------------------------
  # Initialize tracking
  # --------------------------------------------------
  
  n <- nrow(sample_id)
  
  details <- rep("", n)
  good <- rep(TRUE, n)
  
  # --------------------------------------------------
  # Sequence depth
  # --------------------------------------------------
  
  logger::log_info("Checking minimal number of bases: {cutoffs$min_nbase}")
  
  good_nbase <- check_nseq(multiqc, cutoffs$min_nbase)
  
  details[!good_nbase] <- paste(details[!good_nbase], "Not enough reads.")
  good <- good & good_nbase
  
  # --------------------------------------------------
  # GC content
  # --------------------------------------------------
  
  logger::log_info(
    "Checking GC content between {cutoffs$min_gc} and {cutoffs$max_gc}"
  )
  
  good_gc <- check_gc(
    multiqc,
    cutoffs$min_gc,
    cutoffs$max_gc
  )
  
  details[!good_gc] <- paste(details[!good_gc], "Atypical GC content.")
  good <- good & good_gc
  
  # --------------------------------------------------
  # Kraken taxonomy
  # --------------------------------------------------
  
  logger::log_info("Checking taxonomy consistency with MTBC")
  
  taxonomy_result <- evaluate_taxonomy(
    kraken = kraken,
    cutoffs = cutoffs
  )
  
  details[!taxonomy_result$good] <- paste(
    details[!taxonomy_result$good],
    taxonomy_result$details[!taxonomy_result$good]
  )
  
  good <- good & taxonomy_result$good
  
  # --------------------------------------------------
  # Return
  # --------------------------------------------------
  
  data.frame(
    ID = sample_id$ID,
    good = good,
    details = trimws(details),
    stringsAsFactors = FALSE
  )
}