#' Summarize each sample's Kraken2 report into a one-row-per-sample top-taxa table
#'
#' Reads every sample's Kraken2 report file (`metadata$kraken_report_file`)
#' and extracts its top taxa per configured taxonomic level via
#' [get_top_taxa()], then combines the results into one table with a
#' `SampleID` column.
#'
#' @param metadata Sample metadata data frame; must have `ID` and
#'   `kraken_report_file` columns.
#' @param top_taxa Configuration list passed through to [get_top_taxa()]
#'   (taxonomic levels/symbols and how many top taxa to report per level).
#' @return A data frame with one row per sample: `SampleID` plus the
#'   top-taxa columns produced by [get_top_taxa()].
#' @noRd
io_summarize_kraken_reports = function(metadata, top_taxa) {
  reports = lapply(metadata$kraken_report_file, scan, what = "", sep="\n", quiet = T)
  top_taxa_list  = lapply(reports, get_top_taxa, config=top_taxa)
  return(data.frame(SampleID = metadata$ID, 
                    do.call("rbind", top_taxa_list), check.names = F))                        
  
}
