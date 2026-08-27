# Getting a sample information of sample ids, a list of directories 
# in comparative analysis directory, and file patterns.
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
    pos_tab_preexist = io_find_preexist(dir = dirs["Position_Tables"],
                                        sampleids = id,
                                        filename_pattern = patterns$pos_tab, 
                                        step_name =  "Comparative analysis")[[1]]
    if (length(pos_tab_preexist) > 0) {
      pos_tab_preexist = normalizePath(pos_tab_preexist)
      pos_tab_dir = dirname(dirname(pos_tab_preexist))
      return(pos_tab_dir)
    }
     
    variant_preexist = io_find_preexist(dir = dirs["Called"],
                                        sampleids = id,
                                        filename_pattern = patterns$called_varaint, 
                                        step_name =  "Comparative analysis")[[1]]
    if (length(variant_preexist) > 0) {
      variant_preexist = normalizePath(variant_preexist)
      variant_dir = dirname(dirname(variant_preexist))
      return(variant_dir)
    }
    
    uncovered_preexist = io_find_preexist(dir = dirs["Called"],
                                        sampleids = id,
                                        filename_pattern = patterns$called_uncovered,
                                        step_name =  "Comparative analysis")[[1]]
    if (length(uncovered_preexist) > 0) {
      uncovered_preexist = normalizePath(uncovered_preexist)
      uncovered_dir = dirname(dirname(uncovered_preexist))
      return(uncovered_dir)
    }

     return(NULL)
  })
  names(prev_dir) = metadata$ID
  prev_dir = prev_dir[sapply(prev_dir, length)>0]

  if (length(prev_dir) > 0)  {
    msg = announce_prev_results(prev_dir)
    for (m in msg)
      logger::log_info(m, sep = "\n\n")
    
  }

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

  # A human isn't there to answer in a non-interactive (batch/HPC) session,
  # so falling back to "replace" - the current run's freshly-computed
  # results overwrite whatever an earlier run added - rather than aborting
  # over a sample that's simply been re-analyzed.
  if (already_in_ca == "ask_user" && !interactive()) {
    logger::log_warn(paste(c(
      "already_in_ca is 'ask_user' but this session is not interactive;",
      "replacing the previous comparative-analysis results instead of",
      "asking, for:", names(prev_dir)), collapse = "\n"))
    already_in_ca = "replace"
  }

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

