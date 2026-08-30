#' Build the report-ready lineage string for each sample
#'
#' Reads the MTBseq Classification lineage file and reorders it to match
#' `ids` (see [sort_table()]). Combines the Coll lineage code and name into
#' one string, appending the Homolka species call in parentheses whenever it
#' disagrees with both `"M. tuberculosis"`, `"unknown"`, and the Coll
#' lineage name (i.e. it adds genuinely new information). For samples whose
#' Homolka species is a `bovis` variant, additionally checks whether the
#' isolate is BCG (the vaccine strain, distinct from wild-type *M. bovis* -
#' see [is_BCG()]) and, if so, overrides the lineage string to just
#' `"BCG"`.
#'
#' @param lineage_file Path to the MTBseq Classification lineage results
#'   file.
#' @param ids Sample IDs, in report order.
#' @param postabfiles Position-table files for all samples, used by
#'   [is_BCG()] for bovis samples.
#' @param is_BCG_params Parameters passed through to [is_BCG()].
#' @return A character vector of lineage strings, one per `ids` entry.
#' @noRd
get_lineage = function(lineage_file,
                       ids,
                       postabfiles,
                       is_BCG_params) {
  lineage = io_read_table(lineage_file)
  lineage = sort_table(ids = ids, df = lineage, dfname = lineage_file)
  final_lineage = paste(lineage$`Coll lineage (easy)`, 
                        lineage$`Coll lineage_name (easy)`)
  x = lineage$`Homolka species` != "M. tuberculosis" & lineage$`Homolka species` != "unknown" &
    lineage$`Homolka species` != lineage$`Coll lineage_name (easy)`
  if (sum(x))
    final_lineage[x] = paste(final_lineage[x], " (", lineage$`Homolka species`[x], ")", sep = "")
  bovis = grep("bovis", lineage$`Homolka species`)
  # Checking if a bovis strain is BCG
  if (length(bovis)>0) {
    x = sapply(bovis, function(i) {
      id = lineage$SampleID[i]
      logger::log_info("Checking if ", id, " is BCG\n")
      return(is_BCG(id, postabfiles, is_BCG_params))
    })
    if (sum(x) > 0)
      final_lineage[bovis[x]] <- "BCG"
  }
  return(final_lineage)
}



