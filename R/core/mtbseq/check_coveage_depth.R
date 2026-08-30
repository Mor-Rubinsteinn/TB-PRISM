#' Flag samples whose median H37Rv coverage depth is too low
#'
#' Used before adding samples to the comparative-analysis pool: low
#' per-sample coverage can degrade SNP-distance comparisons against other
#' samples, so this identifies which samples fall below `min_cover`.
#'
#' @param metadata Sample metadata with `ID`, `LibNumber` columns.
#' @param statistics MTBseq general statistics table (with `SampleID`,
#'   `LibraryID`, `` `(Any) Coverage median` `` columns), matched to
#'   `metadata` via [id_in_statistics()].
#' @param min_cover Minimum acceptable median coverage depth.
#' @return A list with `good` (logical vector, one per `metadata` row) and
#'   `failed` (character vector of failure explanations, `""` for samples
#'   that passed), both named by `metadata$ID`.
#' @noRd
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

#' Match each sample in metadata to its row in the MTBseq statistics table
#'
#' Matches by both `ID` and `LibNumber`/`LibraryID`, since a sample can have
#' more than one sequencing library. Errors (naming the offending
#' sample/library) if any sample has zero or more than one matching row -
#' both indicate a data problem that would silently corrupt downstream
#' coverage checks if allowed through.
#'
#' @param metadata Sample metadata with `ID`, `LibNumber` columns.
#' @param statistics MTBseq general statistics table with `SampleID`,
#'   `LibraryID` columns.
#' @return `statistics`, reordered/subset to exactly one row per
#'   `metadata` row, in `metadata`'s row order.
#' @noRd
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
