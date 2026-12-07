# This function is used when the table containing all kraken2 results from all
# runs already contains samples from the current run, with different results.
# It asks the users what they would like to do - replace the old results with the
# current ones or keep them and ignore current results.
# Input: 1. A table with all previous kraken2 results,
#        2. A table with kraken2 results from the current run.
#        3. A list of comparisons between samples appearing in both tables, including
#        all the difference.
# Output: The table with kraken2 results from all runs. Sampless from the samples from
#         current run are included according to user's choice.
#
# Uses rbind_by_name(), not plain rbind(), throughout: several branches
# here combine an accumulator that can become a zero-row slice of
# all_kraken with rows from new_kraken - the exact case update_all_kraken.R
# (this function's sibling in the same "ask_user" kraken update-policy
# call chain) was already fixed to guard against, since rbind() silently
# adopts the second argument's column order/type with no validation
# whenever the first is zero-row, even given identical column names.
ask_user_kraken_update = function(all_kraken,
                                  new_kraken,
                                  kraken_compare) {

  # If non of the new samples have previous results, returning concatenation
  #  of both tables
  if (length(kraken_compare)== 0) {
    return(rbind_by_name(all_kraken, new_kraken[!new_kraken$SampleID %in% all_kraken$SampleID, ]))
  }
  
  kraken_step = "Read taxonomy (kraken2)"
  
  # The number of different for each sample
  ndiff = sapply(lapply(kraken_compare, "[[", "diff_table"), nrow)
  
  new_id = new_kraken$SampleID
  totaly_new = setdiff(new_id, all_kraken$SampleID)
  diff_from_old = new_id[new_id %in% all_kraken$SampleID &
                           new_id %in% names(which(ndiff > 0))]
  same_as_old = setdiff(new_id, c(totaly_new, diff_from_old))
  
  new_kraken = new_kraken[new_kraken$SampleID %in% diff_from_old, ]
  old_kraken = all_kraken[all_kraken$SampleID %in% diff_from_old, ]
  all_kraken = rbind_by_name(all_kraken[!all_kraken$SampleID %in% diff_from_old, ],
                             new_kraken[new_kraken$SampleID %in% totaly_new,])

  if (nrow(new_kraken) == 0) return(all_kraken)
  kraken_compare = kraken_compare[ndiff>0]


  # A message summarizing the differences to inform the user:
  msg = "Kraken2 results already found for the following samples:\n"
  if (length(kraken_compare) == 1)
    msg = "Kraken2 results already found for the following sample:\n"
  for (x in kraken_compare) {
    msg = c(msg, x$msg)
    if (nrow(x$diff_table) > 0)
      msg = c(msg, diff_table2msg(x$diff_table))
    msg = c(msg, "\n")
  }
  msg = c(msg,
          "Would you like to replace the previous results with the results from the current run?")
  msg = paste(msg, collapse ="\n")

  options = c("No",
              "Yes")
  if (length(kraken_compare) > 1)
    options = c(options,
                "Decide separately for each sample")
  x = ask_user(msg = msg, options = options, step = kraken_step,
               default = "No")
  if (x == "Decide separately for each sample") {
    # A table with samples which only appear in one table, so they will definitly be
    # in the final table
    kraken = all_kraken
    # For each sample that appear in both tables, adding the results the user 
    # chose for this sample to the table of final results
    for (id in names(kraken_compare)) {
      if (length(kraken_compare[id]) ==0 || nchar(kraken_compare[id]) == 0)
        kraken = rbind_by_name(kraken, new_kraken[new_kraken$SampleID %in% id, ]) else
          kraken = rbind_by_name(kraken, ask_user_kraken_update(
            all_kraken = old_kraken[old_kraken$SampleID == id,],
            new_kraken = new_kraken[new_kraken$SampleID == id,],
            kraken_compare = kraken_compare[id]
      ))
    }
  } else {
    if (x == "No") {
      nomsg = paste(c("The following samples will NOT be replaced in the table of all kraken2 resulsts:",
                      diff_from_old,
                      "Confirm?"), collapse = "\n")
      x = ask_user(msg = nomsg, options =  c("No", "Yes"), step = kraken_step,
                   default = "Yes")
      if (x == "No") {
        kraken = ask_user_kraken_update(all_kraken = all_kraken,
                                        new_kraken = new_kraken,
                                        kraken_compare = kraken_compare)
      } else {
        # Adding results only for samples that are not already in the table of all runs
        return(rbind_by_name(all_kraken, new_kraken[!new_kraken$SampleID %in% all_kraken$SampleID, ]))
      }
    }
    if (x == "Yes") {
      yesmsg = paste(c("The following samples WILL be replaced in the table of all kraken2 resulsts:",
                       diff_from_old,
                       "Confirm?"), collapse = "\n")
      x = ask_user(msg = yesmsg, options =  c("No", "Yes"), step = kraken_step,
                   default = "No")
      if (x == "No") {
        kraken = ask_user_kraken_update(all_kraken = all_kraken,
                                        new_kraken = new_kraken,
                                        kraken_compare = kraken_compare)
      } else {
        # Deleting all previous samples that appear in the current run from the table
        # of all runs, and then adding all samples of the current run.
        return(rbind_by_name(all_kraken[!all_kraken$SampleID %in% new_kraken$SampleID, ], new_kraken))
      }
    }
  }
  return(kraken)
}
