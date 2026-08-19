# Getting a list of Ids, and a vector of failed reasons.
# Returning the Ids to include in comparative analysis
ask_user_add_to_ca = function(ids,
                              failed) {
  
  if (sum(nchar(failed)) == 0)
    return(ids)
  
  if (!setequal(names(failed), ids)) {
    if (length(failed) == length(ids)) 
      names(failed) = ids else
      stop("\'failed\' and \'ids\' have different lengths")
  }
  
  ca_step = "Adding new samples to comparative analysis"

  samples2take = setdiff(ids, names(failed[nchar(failed) > 0]))
  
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
    for (id in names(failed)) {
      samples2take = c(samples2take,
                       ask_user_add_to_ca(ids = id,
                                          failed[names(failed) == id]))
    }
  } else {
    if (x == "No") {
      nomsg = paste(c("The following samples will NOT be added to comparative analysis:",
                      names(failed),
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
                       names(failed),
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

