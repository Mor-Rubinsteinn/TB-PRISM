# Getting a data.frame of sample information and a named list of directories.
# The names of the list are sample names.
# For each sample name, its list value is original directory from which it was
# added to comparative analysis.
# Asking the user whether to replace these files with the files from the current
# run.
# Returning the sample information data.frame without samples that are already
# present and do not needed to be replaced.
ask_user_already_ca = function(ids,
                               prev_dir) {

  if (length(prev_dir) == 0 || sum(dir.exists(unlist(prev_dir))) == 0)
    return(ids)

  ca_step = "Adding new samples to comparative analysis"
  
  prev_dir_id = names(prev_dir)[sapply(prev_dir, dir.exists)]
  samples2take = setdiff(ids, prev_dir_id)

  msg = announce_prev_results(prev_dir)
  msg = paste(c(msg,
                "Would you like to replace the files in comparative analysis with files from the current run?"),
              collapse = "\n\n")
  options = c("No",
              "Yes")
  if (sum(dir.exists(unlist(prev_dir))) > 1) {
    options = c(options,
                "Decide separately for each sample")
  } else {
    msg  = gsub("samples", "sample", msg)
    msg = gsub("files", "file", msg)
  }
  x = ask_user(msg = msg, options = options, step = ca_step)
  if (x == "Decide separately for each sample") {
    for (id in prev_dir_id) {
      samples2take = c(samples2take,
                       ask_user_already_ca(ids = id,
                                           prev_dir[names(prev_dir) == id]))
    }
  } else {
    if (x == "No") {
      nomsg = paste(c("The following samples will NOT be replaced in comparative analysis:",
                      prev_dir_id,
                      "Confirm?"), collapse = "\n")
      x = ask_user(msg = nomsg, options =  c("No", "Yes"), step = ca_step)
      if (x == "No") {
        samples2take = c(samples2take, ask_user_already_ca(ids = ids, prev_dir))
      } else {
        return(samples2take)
      }
    }
    if (x == "Yes") {
      yesmsg = paste(c("The following samples WILL be replaced in comparative analysis:",
                       prev_dir_id,
                       "Confirm?"), collapse = "\n")
      x = ask_user(msg = yesmsg, options =  c("No", "Yes"), step = ca_step)
      if (x == "No") {
        samples2take = c(samples2take, ask_user_already_ca(ids = ids, prev_dir))
      } else {
        return(ids)
      }
    }
  }
  return(samples2take)
}

