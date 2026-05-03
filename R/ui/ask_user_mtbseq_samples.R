ask_user_mtbseq_samples = function(id,
                                   good,
                                   failed_msg = "") {
  if (all(good))
    return(id)
  
  mtbseq_step = "MTBseq"
  samples2take = id[good]
  msg = paste(c("The following samples do not meet cutoffs for MTBseq:",
                paste(id[!good], failed_msg[!good], sep = ": "),
                "Would you still like to include them in MTBseq?"), collapse = "\n")
  if (sum(!good) == 1) {
    msg <- msg |>
      stringr::str_replace("The following samples", "The following sample") |>
      stringr::str_replace("include them", "include it")
  }
  options = c("No",
              "Yes")
  if (sum(!good) > 1)
    options = c(options,
              "Decide separately for each sample")
  x = ask_user(msg = msg, options = options, step = mtbseq_step)
  if (x == "Decide separately for each sample") {
    for (i in which(!good)) {
      samples2take = c(samples2take,
                       ask_user_mtbseq_samples(id[i],
                                               good[i],
                                               failed_msg[i]))
    }
  } else {
    if (x == "No") {
      nomsg = paste(c("The following samples will NOT be included in MTBseq:",
                      id[!good],
                      "Confirm?"), collapse = "\n")
      x = ask_user(msg = nomsg, options =  c("No", "Yes"), step = mtbseq_step)
      if (x == "No") {
        samples2take = ask_user_mtbseq_samples(id, good, failed_msg)
      } else {
        return(samples2take)
      }
    }
  }
  if (x == "Yes") {
    yesmsg = paste(c("The following samples WILL be included in MTBseq:",
                    id[!good],
                    "Confirm?"), collapse = "\n")
    x = ask_user(msg = yesmsg, options =  c("No", "Yes"), step = mtbseq_step)
    if (x == "No") {
      samples2take = ask_user_mtbseq_samples(id, good, failed_msg)
    } else {
      return(id)
    }
  }
  return(samples2take)
}
