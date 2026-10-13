#' Match each sample in metadata to its row in the Kraken2 summary table
#'
#' Matches by `ID` only (unlike [id_in_statistics()], which also matches by
#' library - Kraken2 taxonomy is computed per sample, not per library).
#' Errors (naming the offending sample) if any sample has zero or more than
#' one matching row.
#'
#' @param metadata Sample metadata with `ID` column.
#' @param kraken_summary Kraken2 summary table with a `SampleID` column.
#' @return `kraken_summary`, reordered/subset to exactly one row per
#'   `metadata` row, in `metadata`'s row order.
#' @noRd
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

#' Check whether each sample's top taxon call at a level matches the expected one
#'
#' @param level Taxonomic level to check (e.g. `"species"`), used to build
#'   the `"1st <level>"` column name.
#' @param kraken_summary Kraken2 summary table (already matched to samples,
#'   e.g. via [id_in_kraken_summary()]).
#' @param cutoff A single-element named list/vector whose name is the
#'   expected taxon for this level.
#' @return A list with `good` (logical vector, one per row) and `failed`
#'   (character vector naming the unexpected taxon found, `""` where it
#'   matched).
#' @noRd
check_taxon = function(level, kraken_summary, cutoff) {
  annotation = kraken_summary[paste("1st", level)]
  good = as.vector(annotation == names(cutoff))
  failed = rep("", length(good))
  failed[!good] = paste0(names(annotation), " annotation is ", annotation[!good,], ".") 
  return(list(good = good, failed = failed))
}

#' Check whether each sample's top-taxon read percentage meets a cutoff
#'
#' @param level Taxonomic level to check (e.g. `"species"`), used to build
#'   the `"1st <level> percentage of fragments"` column name.
#' @param kraken_summary Kraken2 summary table (already matched to samples).
#' @param cutoff A single-element named list/vector whose value is the
#'   minimum acceptable percentage and whose name labels the taxon in the
#'   failure message.
#' @return A list with `good` (logical vector, one per row) and `failed`
#'   (character vector describing the shortfall, `""` where it passed).
#' @noRd
check_percent = function(level, kraken_summary, cutoff) {
  percentage = kraken_summary[[paste("1st", level, "percentage of fragments")]]
  # Explicit as.numeric() rather than trusting the column's stored type:
  # this value round-trips through TSV files (io_write_tsv()/io_read_table())
  # across separate pipeline runs, and get_top_taxa.R's own history shows
  # it can silently end up character - comparing that against a numeric
  # cutoff would become a lexicographic string comparison ("100" < "90").
  # !is.na() first: a sample with zero hits at this taxonomic rank has a
  # genuinely-NA percentage, which should fail the cutoff outright (0% of
  # nothing is never >= a positive cutoff) rather than propagate NA
  # through check_annotations()'s `&` into an ambiguous, non-TRUE/FALSE
  # "good" for the whole sample.
  percentage = as.numeric(percentage)
  good = !is.na(percentage) & percentage >= cutoff[[1]]
  failed = rep("", length(good))
  failed[!good] = paste(names(cutoff), "lower than", cutoff[[1]], "percentage.") 
  return(list(good = good, failed = failed))
}

#' Combine taxon-identity and taxon-percentage checks across all levels
#'
#' Runs [check_taxon()] and [check_percent()] for every taxonomic level in
#' `cutoffs` (e.g. species and sub-species) and combines the results: a
#' sample is only `good` if it passes every level's checks, and failure
#' messages from all levels/checks are concatenated.
#'
#' @param kraken_summary Kraken2 summary table (already matched to
#'   samples).
#' @param cutoffs Named list (by taxonomic level) of cutoff specs, each
#'   passed to [check_taxon()]/[check_percent()].
#' @return A list with `good` (logical vector, one per row) and `failed`
#'   (character vector of combined failure messages).
#' @noRd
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
  if (! "species" %in% names(cutoffs)) {
    failed[!good] = paste0(failed[!good]," Most abundant species is ", 
                          kraken_summary[["1st species"]][!good], ".")
  }
  return(list(good = good, failed = failed))
}
