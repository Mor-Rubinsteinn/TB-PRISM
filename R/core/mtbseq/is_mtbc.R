#' Flag samples whose Kraken2 taxonomy doesn't look like MTBC
#'
#' Used before running MTBseq: matches each sample to its Kraken2 summary
#' row (see [id_in_kraken_summary()]) and checks its taxon calls/percentages
#' against `kraken_cutoffs` (see [check_annotations()]) - samples that
#' aren't confidently *Mycobacterium tuberculosis* complex are flagged so
#' they can be excluded (or the user asked what to do) rather than run
#' through the MTB-specific alignment/variant-calling pipeline.
#'
#' @param metadata Sample metadata with `ID` column.
#' @param kraken_summary Kraken2 summary table.
#' @param kraken_cutoffs Cutoff config passed to [check_annotations()].
#' @return A list with `good` (logical vector, one per `metadata` row) and
#'   `failed` (character vector of failure explanations, `""` for samples
#'   that passed).
#' @noRd
is_mtbc = function(metadata,
                   kraken_summary,
                   kraken_cutoffs) {
  # No summary: Kraken2 was skipped (read_taxonomy_policy: skip), so the
  # species was not checked and no sample is excluded for it.
  if (is.null(kraken_summary))
    return(list(good = rep(TRUE, nrow(metadata)), failed = rep("", nrow(metadata))))

  kraken_summary = id_in_kraken_summary(metadata,
                                  kraken_summary)
  
  failed = rep("", nrow(metadata))
  x = check_annotations(kraken_summary, kraken_cutoffs)
  x$failed = sub("^ +", "", x$failed)
  return(x)
}