# A function for getting the n most abundant annotations for a specific taxonomic level
get_top_taxon = function(report, taxonname, taxonsymbol, n=2) {
  if (n < 1) return(NULL)
  
 # Taking only rows corresponding to the taxonomic level in question
  taxon = report[grep(paste("\t", taxonsymbol,"\t", sep =""), report)]
  taxon = gsub("^ *", "", taxon)
  
  # creating a data.frame of scientific names and percentages, 
  # sorted from most to least abundant in the sample  
  if (length(taxon) == 0) {
    taxontable = data.frame(percentage = "", Nreads="", Scientific_Name="")
  } else {
    taxontable = t(as.data.frame(strsplit(taxon, split = "\t")))
    rownames(taxontable) = NULL
    taxontable = gsub("^ *", "", taxontable)
    taxontable = taxontable[, c(1:2, 6), drop = F]
    colnames(taxontable) =  c("percentage", "Nreads", "Scientific_Name")
    taxontable = as.data.frame(taxontable)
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

# Getting a one-line information with most abundant taxa for chosen taxonomic levels
get_top_taxa = function(report, config) {
  top_taxa = lapply(seq_len(length(config$taxonnames)), function(i)
    get_top_taxon(report, 
                  taxonname = config$taxonnames[i], 
                  taxonsymbol = config$taxonsymbols[i],
                  n=config$ntop))
  top_taxa = do.call("cbind", top_taxa)
  return(top_taxa)
}
