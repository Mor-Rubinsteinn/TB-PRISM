# Getting a data.frame of sample information and a named list of directories.
# The names of the list are sample names.
# For each sample name, its list value is original directory from which it was
# added to comparative analysis.
# Asking the user whether to replace these files with the files from the current
# run.
# Returning the sample information data.frame without samples that are already
# present and do not needed to be replaced.
ask_user_add_to_ca = function(ids,
                              failed) {
  
  if (sum(nchar(failed)) == 0)
    return(ids)
  
  if (!setequal(names(failed) ids)) {
    if (length(failed) == length(ids)) 
      names(failed) = ids else
      stop("\'failed\' and \'ids\' have different lengths")
  }
  
  ca_step = "Adding new samples to comparative analysis"

  samples2take = setdiff(ids, names(failed))
  
  msg = paste(c(failed, paste("Do you stil want to include them in the list of ", 
              "samples for comparative analysis?")), collapse = "\n")
  
  options = c("No",
              "Yes")
  if (sum(nchar(failed) > 0) > 1) { 
    options = c(options,
                "Decide separately for each sample")
  } else {
    msg  = gsub("them", "it", msg)
  }
  x = ask_user(msg = msg, options = options, step = ca_step)
  if (x == "Decide separately for each sample") {
    for (id in prev_dir_id) {
      samples2take = c(samples2take,
                       ask_user_add_to_ca(ids = id,
                                          failed[names(failed) == id]))
    }
  } else {
    if (x == "No") {
      nomsg = paste(c("The following samples will NOT be added to comparative analysis:",
                      prev_dir_id,
                      "Confirm?"), collapse = "\n")
      x = ask_user(msg = nomsg, options =  c("No", "Yes"), step = ca_step)
      if (x == "No") {
        samples2take = c(samples2take, ask_user_add_to_ca(ids = ids, failed))
      } else {
        return(samples2take)
      }
    }
    if (x == "Yes") {
      yesmsg = paste(c("The following samples WILL BE ADDED to comparative analysis:",
                       prev_dir_id,
                       "Confirm?"), collapse = "\n")
      x = ask_user(msg = yesmsg, options =  c("No", "Yes"), step = ca_step)
      if (x == "No") {
        samples2take = c(samples2take, ask_user_add_to_ca(ids = ids, failed))
      } else {
        return(ids)
      }
    }
  }
  return(samples2take)
}

