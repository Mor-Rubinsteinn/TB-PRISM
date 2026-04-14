# Getting a list of sample ids, 

check_if_already_in_ca = function(sampleID,
                                  dirs, 
                                  patterns, 
                                  already_in_ca) {
  names(dirs) = basename(dirs)
  
  # Getting the directory with previous sequencing of the current samples
  prev_dir = lapply(sampleID$ID, function(id) {
    id_pos_tab = io_find_preexist(dir = dirs["Position_Tables"], 
                                  sampleids = id, 
                                  filename_pattern = patterns$pos_tab)[[1]]
    if (length(id_pos_tab) > 0) {
      id_pos_tab = normalizePath(id_pos_tab)
      return(dirname(dirname(id_pos_tab)))
    }
    id_variant = io_find_preexist(dir = dirs["Called"], 
                                  sampleids = id, 
                                  filename_pattern = patterns$called_varaint)[[1]]
    if (length(id_variant) > 0) {
      id_variant = normalizePath(id_variant)
      return(dirname(dirname(id_variant)))
    }
    id_uncovered = io_find_preexist(dir = dirs["Called"], 
                                    sampleids = id, 
                                    filename_pattern = patterns$called_uncovered)[[1]]
    if (length(id_uncovered) > 0) {
      id_uncovered = normalizePath(id_uncovered)
     return(dirname(dirname(id_uncovered)))
    }
    return(NULL)
  })
  names(prev_dir) = sampleID$ID
  prev_dir = prev_dir[sapply(prev_dir, length)>0]
  if (length(prev_dir) == 0) return(sampleID)
  
  msg = announce_prev_results(prev_dir)
  cat(msg, sep = "\n\n")
  return(prev_dir)
  # Ignoring samples from the current directry that were already added 
  x = names(which(sapply(prev_dir, function(x) x == getwd())))
  sampleID = sampleID[!sampleID$ID %in% x, ]
  prev_dir = prev_dir[!names(prev_dir) %in% x]
  return(prev_dir)
}

announce_prev_results = function(prev_dir) {
  m_d = "Samples were already added to comparative analysis from direcotries:"
  m1_d = "Sample ID was already added to comparative analysis from direcotries:"
  m_d1 = "Samples were already added to comparative analysis from direcotry"
  m1_d1 = "Sample ID was already added to comparative analysis from direcotry"
  msg = character()
  while(length(prev_dir) >0) {
    pd = prev_dir[[1]]
    same = which(sapply(prev_dir, function(x) setequal(x, pd)))
    id = names(prev_dir[same])
    if (length(same) > 1) {
      id_string = paste(paste(id[seq_len(length(id)-1)], collapse = ", ")
                        , id[length(id)], sep = " and ")
    } 
    pd_string = paste(pd, collapse = "\n")
    
    if (length(same) > 1 & length(pd) >1) {
      m = sub("Samples", paste("Samples", id_string), m_d)
      m = paste(m, pd_string, sep = "\n")
    }
    if (length(same) == 1 & length(pd) >1) {
      m = sub("ID", id, m1_d)
      m = paste(m, pd_string, sep = "\n")
    }
    if (length(same) > 1 & length(pd) == 1) {
      m = sub("Samples", paste("Samples", id_string), m_d1)
      m = paste(m, pd_string, sep = "\n")
    }
    if (length(same) == 1 & length(pd) == 1) {
      m = sub("ID", id, m1_d1)
      m = paste(m, pd_string, sep = "\n")
    }
    msg = c(msg, m)
    prev_dir = prev_dir[-same]
  }
  return(msg)
}
    
already_in_ca_decide = function(sampleID, msg, id_in_ca, already_in_ca) {
  
  sampleID = switch (already_in_ca,
                     "skip" = sampleID[!sampleID$ID %in% id_in_ca, ],
                     "replace" = sampleID, 
                     "ask_user" = ui_in_ca_ask_user(sampleID = sampleID, 
                                                       msg = msg,
                                                       id_in_ca = id_in_ca),
                     "quit" = stop(msg),
                     stop("Invalid choice of kraken update policy")
  )
  return(sampleID)
}
     
  