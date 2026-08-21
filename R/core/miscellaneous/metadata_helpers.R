

# Ordering the table with results of some analysis by the order of the samples
# in sampleid.
# each id in sampleid must have exactly ntimes results
# otherwise, returning NULL
order_by_sampleid = function(result_table, id_column, sampleid, ntimes) {
  id_ind = lapply(sampleid$ID, function(id)
    grep(paste0("^", id, "[^A-Z0-9a-z]"), result_table[[id_column]]))
  lib_ind = lapply(sampleid$LibNumber, function(lib)
    grep(paste0("[^A-Z0-9a-z]", lib,  "[^A-Z0-9a-z]"), result_table[[id_column]]))
  x = all(sapply(id_ind, length) == ntimes)
  if (x) {
    x = sapply(seq_len(length(lib_ind)), function(i)
      all(lib_ind[[i]] %in% id_ind[[i]]))
    if (all(x)) {
      id_ind = unlist(id_ind)
      result_table = result_table[id_ind, ]
      result_table[[id_column]] = sampleid$ID
      return(result_table)
    }
  }
  return(NULL)
}


# Checking that each id has one matching files in a list of filenames.
# Returning the file list orderd by the ids
sort_files_by_id = function(ID, filelist, mustall = FALSE) {
  ind = lapply(ID, function(id) 
    grep(paste0("^", id, "[^A-Za-z0-9]"), basename(filelist)))
  if (!all(sapply(ind, length) == 1)) {
    dirs = unique(dirname(filelist))
    x = sapply(ind, length) ==0
    if (any(x) & mustall)
      stop(paste(paste(ID[x], 
                       "have no files in", 
                       paste(dirs, collapse = "\n")), collapse = "\n"))
    x = sapply(ind, length) >1
    if (any(x))
      stop(paste(paste(ID[x], 
                       "have more than one file in", 
                       paste(dirs, collapse = "\n")), collapse = "\n"))
  }
  filelist = filelist[unlist(ind)]
  names(filelist) = ID[sapply(ind, length) ==1]
  return(filelist)
}

find_id_in_table = function(ID, 
                            df, 
                            id_column, 
                            must1 = TRUE, 
                            mustall = TRUE,
                            IDname = "ID") {
  
  ind = lapply(ID, function(id) which(df[[id_column]] == id))
  
  # If all IDs must be present
  if (mustall & any(sapply(ind, length) == 0))
    stop(paste0("some, ", IDname, "s,  match no ", id_column))
  # If an ID is not allowd to have more than one match
  if (must1 & any(sapply(ind, length) >1))
    stop(paste0("some, ", IDname, "s,  match more than one ", id_column))
  return(ind)
}
