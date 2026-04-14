# A function for getting the n most abundant annotations for a specific taxonomic level
get_top_taxon = function(taxonname, taxonsymbol, report, n_highest=2) {
  taxon = report[grep(paste("\t", taxonsymbol,"\t", sep =""), report)]
  taxon = gsub("^ *", "", taxon)
  if (length(taxon) == 0) {
    taxontable = data.frame(percentage = "", Nreads="", NCBI_taxonomicID="", Scientific_Name="")
  } else {
    taxontable = t(as.data.frame(strsplit(taxon, split = "\t")))
    rownames(taxontable) = NULL
    taxontable = gsub("^ *", "", taxontable)
    taxontable = taxontable[, c(1:2, 5:6), drop = F]
    colnames(taxontable) =  c("percentage", "Nreads", "NCBI_taxonomicID", "Scientific_Name")
    taxontable = as.data.frame(taxontable)
    taxontable$Nreads = as.numeric(as.character(taxontable$Nreads))
    taxontable = taxontable[order(taxontable$Nreads, decreasing = T), ]
  }
  if (n_highest < 1) return(NULL)
  top_taxon = data.frame(id="id")
  for (i in 0:(n_highest-1)) {
    if (nrow(taxontable) > i) {
      top_taxon = cbind(top_taxon, data.frame(taxontable$Scientific_Name[i+1]))
      top_taxon = cbind(top_taxon, data.frame(taxontable$percentage[i+1]))
    } else {
      top_taxon = cbind(top_taxon, data.frame(""))
      top_taxon = cbind(top_taxon, data.frame(0))
    }
  }
  title_prefix = c("1st", "2nd", "3rd")
  if (n_highest > 3) title_prefix = c(title_prefix, paste(4:n_highest, "th", sep = ''))
  taxon_name_title = paste(title_prefix, "most abundant", taxonname)
  taxon_name_title = sub("1st most", "Most", taxon_name_title)
  names(top_taxon)[seq(2, length(top_taxon)-1, by=2)] = taxon_name_title[1:n]
  precentage_title = paste(title_prefix, taxonname, "Percentage of fragments")
  names(top_taxon)[seq(3, length(top_taxon), by=2)] = precentage_title[1:n]
  return(top_taxon[-1])
}

# Getting a one-line inforamtion with most abundant taxons for chosen taxonomic levels
sample_summary = function(id, id_report, taxonnames, taxonsymbols, n_highest=2) {
  if (length(taxonnames) != length(taxonsymbols))
    stop("taxonnames is not the same length as taxonsymbols")
  id_top_taxons = lapply(1:length(taxonnames), function(i)
    get_top_taxon(taxonnames[i], taxonsymbols[i], id_report, n_highest=n_highest))
  id_top_taxons = do.call("cbind", id_top_taxons)
  id_top_taxons = cbind(data.frame(SampleID = id), id_top_taxons)
  return(id_top_taxons)
}
