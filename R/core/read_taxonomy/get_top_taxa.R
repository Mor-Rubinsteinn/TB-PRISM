#' Get the N most abundant taxa at one taxonomic level, from a Kraken2 report
#'
#' Filters the raw Kraken2 report lines down to the given taxonomic level
#' (identified by its rank symbol, e.g. `"S"` for species), parses out the
#' percentage of reads, read count, and scientific name from each line,
#' sorts by read count descending, and flattens the top `n` into a single
#' wide row (`"<n>st <taxonname>"`, `"<n>st <taxonname> percentage of
#' fragments"`, ... columns) suitable for combining into a one-row-per-sample
#' summary table.
#'
#' @param report Character vector of lines from a Kraken2 report file.
#' @param taxonname Human-readable label for this taxonomic level (e.g.
#'   `"species"`), used to build output column names.
#' @param taxonsymbol Kraken2 rank-code symbol identifying this taxonomic
#'   level in the report (e.g. `"S"`).
#' @param n Number of top taxa to keep.
#' @return `NULL` if `n < 1`. Otherwise a one-row, wide data.frame with `n`
#'   pairs of columns (scientific name and percentage), blank-filled if
#'   fewer than `n` taxa exist at this level.
#' @noRd
get_top_taxon = function(report, taxonname, taxonsymbol, n=2) {
  if (n < 1) return(NULL)
  
 # Taking only rows corresponding to the taxonomic level in question
  taxon = report[grep(paste("\t", taxonsymbol,"\t", sep =""), report)]
  taxon = gsub("^ *", "", taxon)
  
  # creating a data.frame of scientific names and percentages, 
  # sorted from most to least abundant in the sample  
  if (length(taxon) == 0) {
    taxontable = data.frame(percentage = NA_real_, Nreads = NA_real_, Scientific_Name = "")
  } else {
    taxontable = t(as.data.frame(strsplit(taxon, split = "\t")))
    rownames(taxontable) = NULL
    taxontable = gsub("^ *", "", taxontable)
    taxontable = taxontable[, c(1:2, 6), drop = F]
    colnames(taxontable) =  c("percentage", "Nreads", "Scientific_Name")
    taxontable = as.data.frame(taxontable)
    # percentage stayed character here even though it's compared numerically
    # downstream (is_mtbc_helper.R's check_percent()) - once this flows
    # through io_read_table() (which fixes up genuinely-blank source cells
    # back to "" even in a column read.delim() inferred as numeric), even
    # ONE sample anywhere in the accumulated cross-run summary with no
    # hits at this rank (using the "" placeholder above) turned the whole
    # percentage column to character for every sample, forever, silently
    # making the MTBC cutoff check a lexicographic string comparison
    # ("100" < "90") instead of a numeric one.
    taxontable$percentage = as.numeric(as.character(taxontable$percentage))
    taxontable$Nreads = as.numeric(as.character(taxontable$Nreads))
    taxontable <- taxontable |> # sorting
      dplyr::arrange(desc(Nreads))
  }
  taxontable = taxontable[1:n,  c("Scientific_Name", "percentage")]
  
  # Flattening the data.frame
  top_taxon <- taxontable |>
    dplyr::mutate(id = dplyr::row_number()) |>
    tidyr::pivot_wider(
      names_from = id,
      values_from = c(Scientific_Name, percentage),
      names_vary = "slowest"
    )
  

  # Giving titles
  title_prefix = c("1st", "2nd", "3rd")
  if (n > 3) title_prefix = c(title_prefix, paste(4:n, "th", sep = ''))
  # taxon_name_title = paste(title_prefix, "most abundant", taxonname)
  # taxon_name_title = sub("1st most", "Most", taxon_name_title)
  taxon_name_title = paste(title_prefix, taxonname)
  names(top_taxon)[seq(1, length(top_taxon), by=2)] = taxon_name_title[1:n]
  precentage_title = paste(title_prefix, taxonname, "percentage of fragments")
  names(top_taxon)[seq(2, length(top_taxon), by=2)] = precentage_title[1:n]
  return(top_taxon)
}

#' Get the most abundant taxa for every configured taxonomic level
#'
#' Runs [get_top_taxon()] once per taxonomic level listed in `config`, and
#' column-binds the results into a single one-row summary.
#'
#' @param report Character vector of lines from a Kraken2 report file.
#' @param config A list with parallel vectors `taxonnames` (human-readable
#'   labels), `taxonsymbols` (Kraken2 rank-code symbols), and `ntop`
#'   (number of top taxa to keep per level).
#' @return A one-row data.frame combining [get_top_taxon()]'s output across
#'   every configured taxonomic level.
#' @noRd
get_top_taxa = function(report, config) {
  top_taxa = lapply(seq_len(length(config$taxonnames)), function(i)
    get_top_taxon(report, 
                  taxonname = config$taxonnames[i], 
                  taxonsymbol = config$taxonsymbols[i],
                  n=config$ntop))
  top_taxa = do.call("cbind", top_taxa)
  return(top_taxa)
}
