
delete_by_read_file = function(myfile){
  if (!file.exists(myfile)) return(NULL)
  logger::log_info("Delete file with per-read assignment {myfile}")
  file.remove(myfile) # Delete file with per-read assignment
}


# Getting a one-line inforamtion with most abundant taxons for chosen taxonomic levels
sample_summary = function(id, id_report, taxonnames, taxonsymbols, n=2) {
  id_top_taxons = lapply(seq_len(length(taxonnames)), function(i)
    get_top_taxon(report = id_report, taxonname = taxonnames[i],
                  taxonsymbol = taxonsymbols[i], n = 2))
  id_top_taxons = do.call("cbind", id_top_taxons)
  return(id_top_taxons)
}

getidinall = function(kraken, all_kraken) {
  kraken$SampleID[kraken$SampleID %in% all_kraken$SampleID]
}


# Comparing summarized results of two different kraken2 runs.
# They will be considered almost the same if the first annotation of each taxonomic 
# level is the same, and the difference in percentages is no more than diff_cutoff.
# Alternatively, if the annotation is different, but the highest annotation for this
# level is still lower than min_annot_cutoff, the results will still be considered 
# as (almost) the same.

# Reporting a result to be 'almost the same' is vage, and the users will probably ask
# themselves what exactly 'almost' means. So instead I will report the detailed differences
# in this case too, but add a comment that this is considered almost the same.
compare_id_kraken_summary = function(id_new_kraken, id_all_kraken, diff_cutoff, min_annot_cutoff) {
  id = id_new_kraken$SampleID
  msg = paste(id, "is already in the table of all previous results,")
  # First case: The results are identical
  if (all(id_new_kraken == id_all_kraken))
    return(paste(msg, "and the previous results are the same as the ones."))
  
  # Second case: The results are almost the same. (Minor differences could result 
  # from differences in kraken database and kraken2 version)
  first_name = names(id_new_kraken)[grep("^most", names(id_new_kraken), ignore.case = T)]
  first_percent = names(id_new_kraken)[grep("1st", names(id_new_kraken), ignore.case = T)]
  same_first_taxon = id_new_kraken[first_name] == id_all_kraken[first_name]
  almost_same = FALSE
  if (all(same_first_taxon)) {
    if (all(abs(id_new_kraken[first_percent] - id_all_kraken[first_percent]) 
            <= diff_cutoff))
      almost_same = TRUE
  } else {
    if (all(same_first_taxon | (id_new_kraken[first_percent] <= min_annot_cutoff &
                                id_all_kraken[first_percent] <= min_annot_cutoff)))
      almost_same = TRUE
  }
  if (almost_same)
    msg = paste(msg, "and the previous results are almost the same as the new ones:") else  
    msg = paste(msg, "however, the previous results are not the same as the present ones:")
  x = id_new_kraken == id_all_kraken
  add2msg = data.frame(names(id_new_kraken)[!x],
                       unlist(all_kraken[all_kraken$SampleID==id, !x]), 
                       unlist(id_new_kraken[id_new_kraken$SampleID==id, !x]))
  rownames(add2msg) = NULL
  colnames(add2msg) = c("", "Previous run", "This run")
  
  for(i in seq_len(length(add2msg))) {
    mn = max(nchar(add2msg[[i]]))
    add2msg[[i]] = paste0(add2msg[[i]], strrep(" ", mn-nchar(add2msg[[i]])))
    names(add2msg)[i] = paste0(names(add2msg)[i], strrep(" ", mn-nchar(names(add2msg)[i])))
  }
  msg = paste(c(msg, paste(colnames(add2msg), collapse = "\t"), 
                apply(add2msg, 1, paste, collapse = "\t")), collapse = "\n")
  return(msg)
}

compare_kraken_summary = function(new_kraken, all_kraken, diff_cutoff, min_annot_cutoff) {
  names_new = names(new_kraken)[grep("^dir", names(new_kraken), ignore.case = T, invert = T)]
  names_all = names(all_kraken)[grep("^dir", names(all_kraken), ignore.case = T, invert = T)]
  if (!all(names_new %in% names_all)) 
    return(paste("Different column names:", paste(setdiff(names_new, names_all), collapse = "\n")))
  xinall = new_kraken$SampleID %in% all_kraken$SampleID
  if (sum(xinall) ==0) return(character())
  same = sapply(new_kraken$SampleID[xinall], function(id)
    compare_id_kraken_summary(new_kraken[new_kraken$SampleID == id, names_new], 
                              all_kraken[all_kraken$SampleID == id, names_new], 
                              diff_cutoff, min_annot_cutoff))
  return(same)
}
