# Getting a sample information of sample ids,
# list of directories in comparative analysis, and file patterns.
# for each sample in metadata, check if it already has files matching the file
# patterns in the given directories. If so, returning the original directory from
# of this file (Usually the file in the comparative analysis is a symbolic link
# to the original file).

check_if_already_in_ca = function(metadata,
                                  dirs,
                                  patterns) {
  names(dirs) = basename(dirs)

  # Getting the directory with previous sequencing of the current samples
  prev_dir = lapply(metadata$ID, function(id) {
    pos_tab_dir = already_in_ca_helper(dir = dirs["Position_Tables"],
                                       id = id,
                                       filename_pattern = patterns$pos_tab, 
                                       step_name = "Comparative analysis")
    if (length(pos_tab_dir) > 0) return(pos_tab_dir)
    
    variant_dir = already_in_ca_helper(dir = dirs["Called"],
                                       id = id,
                                       filename_pattern = patterns$called_varaint, 
                                       step_name = "Comparative analysis")
    if (length(variant_dir) > 0) return(variant_dir)
    
    uncovered_dir = io_find_preexist(dir = dirs["Called"],
                                     sampleids = id,
                                     filename_pattern = patterns$called_uncovered, 
                                     step_name = "Comparative analysis")
    if (length(uncovered_dir) > 0) return(uncovered_dir)
    
    return(NULL)
  })
  names(prev_dir) = metadata$ID
  prev_dir = prev_dir[sapply(prev_dir, length)>0]
  if (length(prev_dir) == 0) return(prev_dir)

  msg = announce_prev_results(prev_dir)
  logger::log_info(msg, sep = "\n\n")
  return(prev_dir)
 }

# Getting a named list of directories. The names of the list are sample name.
# Returning a message saying which sample was already added to comparative analysis
# from which original directory.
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


already_in_ca_decide = function(metadata, prev_dir, already_in_ca) {

  metadata = switch (already_in_ca,
                     "skip" = metadata[!metadata$ID %in% names(prev_dir), ],
                     "replace" = metadata,
                     "ask_user" = metadata[metadata$ID %in%
                                             ask_user_already_ca(ids = metadata$ID,
                                                                 prev_dir = prev_dir), ],
                     "quit" = stop("Aborting: sample already in comparative analysis."),
                     stop("Invalid choice of policy for samples already added to comparative analysis")
  )
  return(metadata)
}

