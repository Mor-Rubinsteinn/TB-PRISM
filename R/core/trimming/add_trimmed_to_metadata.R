#' Add the paths of each sample's trimmed R1/R2 fastq files to its metadata row
#'
#' For each sample ID, looks up its pre-existing files (`preexist[[id]]`,
#' e.g. the trimmed-output directory listing) and picks out the one whose
#' name matches `trimmed_pattern` with the read marker forced to `1` (for
#' `R1_trimmed`) or `2` (for `R2_trimmed`).
#'
#' @param metadata A data.frame with an `ID` column.
#' @param preexist A named list, keyed by sample ID, of that sample's
#'   pre-existing trimmed file path(s).
#' @param trimmed_pattern Regex pattern (containing a `1` or `2` read
#'   marker) identifying a trimmed fastq filename.
#' @return `metadata` with two new columns, `R1_trimmed` and `R2_trimmed`,
#'   holding the normalized path to each sample's trimmed R1/R2 file.
#' @noRd
add_trimmed_to_metadata = function(metadata,
                                   preexist, 
                                   trimmed_pattern) {
  metadata$R1_trimmed = sapply(metadata$ID, function(id) {
    x = preexist[[id]]
    x = x[grep(
      # sub("(?<=[_.])(R?)2(?=[_.])", "\\11", trimmed_pattern, perl = TRUE), 
      sub("2", "1", trimmed_pattern, perl = TRUE), 
      basename(x))]
    normalizePath(x)
  })
  metadata$R2_trimmed = sapply(metadata$ID, function(id) {
    x = preexist[[id]]
    x = x[grep(
      # sub("(?<=[_.])(R?)1(?=[_.])", "\\12", trimmed_pattern, perl = TRUE), 
      sub("1", "2", trimmed_pattern, perl = TRUE), 
      basename(x))]
    normalizePath(x)
  })
  metadata
}
