# Checking if we have enough memory to copy the kraken data base to RAM and save time:
# The '--use_mmap' option allows loading the database 
# once for all samples. This saves time by not loading the database for each 
# sample again and again.
# If we have enough RAM (larger than kraken DB size), we can copy our DB 
# into rampath and run kraken2 with --memory-mapping


# Checking the available RAM size:
check_avaliable_ram = function() {
  x = system("free", intern = T)
  x = strsplit(x, split = " +")
  ram = x[[2]][x[[1]] == "free"]
  ram = as.numeric(ram)
  logger::log_info("Free ram memory: {ram}")
  return(ram)
}

# enough_memory = function(dir) {
#   x = system(paste("du", shQuote(dir)), intern = T)
#   if (length(grep("^[0-9]+( |\t)", x)) ==0) dbsize = 0 else
#     dbsize = as.numeric(gsub("( |\t).*", "",x))
#   dbsize = sum(dbsize)
#   logger::log_info("Kraken database size: {dbsize}")
#   # Taking a little safety margin
#   return(ram > dbsize * 1.02)
# }

# copying kraken database to RAM
db2ram = function(kraken_database_path, rampath) {
  nospace_msg = paste("Not enough space in ram memory for kraken database.",
  "The databse will be loaded separately for each sample.")
  if (enough_memory(kraken_database_path)) {
    msg = "Copying kraken database to ram memory"
    logger::log_info(msg)
    x = system(paste("cp -r", kraken_database_path, rampath))
    if (x != 0) {
      logger::log_info("Copying failed.")
    }
    return(x == 0)
  } else {
    cat("\n", nospace_msg, sep="")
    logger::log_info(msg = nospace_msg)
    return(FALSE)
  }
}

# Removing kraken database fro RAM
rmdbfromram = function(kraken_database_path, rampath) {
  if (dir.exists(file.path(rampath, basename(kraken_database_path))))
    unilnk(file.path(rampath, basename(kraken_database_path)))
}

# Runnig kraken2 on a sample
run_kraken = function(id, r1, r2, cmd) {
  # cmd = gsub("r1", r1, gsub("r2", r2, gsub("id", id, cmd)))
  cmd <- cmd |> 
    gsub("id", id) |>
    gsub("r1", r1) |>
    gsub("r2", r2)
  # Run kraken
  logger::log_info(cmd)
  x = system(cmd)
  if (x != 0) {
    logger::log_error("Kraken2 run failed.")
    if (length(grep("--memory-mapping", cmd)) >0) {
      cmd  = sub(" --memory-mapping", "", cmd)
      logger::log_info("Trying to run without memmory-mapping")
      logger::log_info(cmd)
      x = system(cmd)
      if (x != 0) 
        logger::log_error("Kraken2 run failed.")
    }
  }
  if (x != 0)
    stop(paste("command failed", cmd))
  return(x ==0)
}

delete_by_read_file = function(myfile){
  if (!file.exists(myfile)) return(NULL)
  logger::log_info("Delete file with per-read assignment {myfile}")
  file.remove(myfile) # Delete file with per-read assignment
}


# Functions for summarizing top taxons from a report created by kraken2:
# A function for getting the n most abundant annotations for a specific taxonomic level
# get_top_taxon = function(taxonname, taxonsymbol, report, n=2) {
#   taxon = report[grep(paste("\t", taxonsymbol,"\t", sep =""), report)]
#   taxon = gsub("^ *", "", taxon)
#   if (length(taxon) == 0) {
#     taxontable = data.frame(percentage = "", Nreads="", NCBI_taxonomicID="", Scientific_Name="")
#   } else {
#     taxontable = t(as.data.frame(strsplit(taxon, split = "\t")))
#     rownames(taxontable) = NULL
#     taxontable = gsub("^ *", "", taxontable)
#     taxontable = taxontable[, c(1:2, 5:6), drop = F]
#     colnames(taxontable) =  c("percentage", "Nreads", "NCBI_taxonID", "Scientific_Name")
#     taxontable = as.data.frame(taxontable)
#     taxontable$Nreads = as.numeric(as.character(taxontable$Nreads))
#     taxontable = taxontable[order(taxontable$Nreads, decreasing = T), ]
#   }
#   if (n < 1) return(NULL)
#   top_taxon = data.frame(id="id")
#   for (i in 0:(n-1)) {
#     if (nrow(taxontable) > i) {
#       top_taxon = cbind(top_taxon, data.frame(taxontable$Scientific_Name[i+1]))
#       top_taxon = cbind(top_taxon, data.frame(taxontable$percentage[i+1]))
#     } else {
#       top_taxon = cbind(top_taxon, data.frame(""))
#       top_taxon = cbind(top_taxon, data.frame(0))
#     }
#   }
#   title_prefix = c("1st", "2nd", "3rd")
#   if (n > 3) title_prefix = c(title_prefix, paste(4:n, "th", sep = ''))
#   taxon_name_title = paste(title_prefix, "most abundant", taxonname)
#   taxon_name_title = sub("1st most", "Most", taxon_name_title)
#   names(top_taxon)[seq(2, length(top_taxon)-1, by=2)] = taxon_name_title[seq_len(n)]
#   precentage_title = paste(title_prefix, taxonname, "Percentage of fragments")
#   names(top_taxon)[seq(3, length(top_taxon), by=2)] = precentage_title[seq_len(n)]
#   return(top_taxon[-1])
# }

# Getting a one-line inforamtion with most abundant taxons for chosen taxonomic levels
sample_summary = function(id, id_report, taxonnames, taxonsymbols, n=2) {
   id_top_taxons = lapply(seq_len(length(taxonnames)), function(i)
    get_top_taxon(taxonnames[i], taxonsymbols[i], id_report, n=2))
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
compare_id_kraken_summary_old = function(id_new_kraken, id_all_kraken, diff_cutoff, min_annot_cutoff) {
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
    return(paste(msg, "and the previous results are almost the same as the new ones."))
  
  msg = paste(msg, "however, the previous results are not the same as the present ones.\n")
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
