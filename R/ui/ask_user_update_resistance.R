# Asking the user what to do when the resistance results are different than the
# previous ones. Should the new results replace the old ones in the directory of
# all resistance results from all runs?
ask_user_update_resistance = function(ids,
                                      msg,
                                      difflist) {


  difflist = difflist[sapply(difflist, length) >0]
  difflist = difflist[sapply(difflist, function(x) sum(nchar(x))) >0]

  if (length(unlist(difflist)) == 0)
    return(ids)
  
  res_step = "Drug resistance"

  difflist_id = names(difflist)
  samples2take = setdiff(ids, difflist_id)
  
  difflist_msg = sapply(difflist_id, function(id)
    gsub("\n", "\n ", paste0(id, ":\n", paste(difflist[[id]], collapse = "\n"))))
  names(difflist_msg) = difflist_id
  

  add2msg = paste("Would you like to replace resistance results for these",
                  "samples in the directory of all resistance results from all runs?")
  options = c("No",
              "Yes")
  if (length(difflist) > 1) {
    options = c(options,
                "Decide separately for each sample")
  } else {
    msg = gsub("samples", "sample", msg)
    add2msg = gsub("samples", "sample", add2msg)
    add2msg = gsub("these", "this", add2msg)

  }
  
  x = ask_user(msg = paste(c(msg, difflist_msg, add2msg), collapse = "\n\n"), options = options, step = res_step,
               default = "No")
  if (x == "Decide separately for each sample") {
    for (id in difflist_id) {
      samples2take = c(samples2take,
                       ask_user_update_resistance(ids = id,
                                           msg = msg,
                                           difflist = difflist[names(difflist) == id]))
    }
  } else {
    if (x == "No") {
      nomsg = paste(c(paste("The resistance resutls of the folllowing samples",
                            "will NOT be replaced in the directory of all",
                            "resistance results from all runs"),
                      difflist_id,
                      "Confirm?"), collapse = "\n")
      x = ask_user(msg = nomsg, options =  c("No", "Yes"), step = res_step,
                   default = "Yes")
      if (x == "No") {
        samples2take = ask_user_update_resistance(ids = ids,
                                                 msg = msg,
                                                 difflist = difflist)
      } else {
        return(samples2take)
      }
    }
    if (x == "Yes") {
      yesmsg = paste(c(paste("The resistance resutls of the folllowing samples",
                              "WILL be replaced in the directory of all",
                              "resistance results from all runs"),
                       difflist_id,
                       "Confirm?"), collapse = "\n")
      x = ask_user(msg = yesmsg, options =  c("No", "Yes"), step = res_step,
                   default = "No")
      if (x == "No") {
        samples2take = ask_user_update_resistance(ids = ids,
                                                  msg = msg,
                                                  difflist = difflist)
      } else {
        return(ids)
      }
    }
  }
  return(samples2take)
}
