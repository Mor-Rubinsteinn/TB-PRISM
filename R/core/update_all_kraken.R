# This function is used for updating the table containing all kraken2 results 
# from all runs, with results from the current run.  w
# Input: 1. A table with kraken2 results from the current run,
#        2. A table with all previous kraken2 results,
#        3. A list of comparisons between samples appearing in both tables, including
#        all the difference.
# Output: The table with kraken2 results from all runs, including the samples from
#         current run.+
update_all_kraken = function(new_kraken,
                             all_kraken,
                             kraken_compare,
                             update_policy) {
  if (length(all_kraken) ==0 || nrow(all_kraken) == 0) return(new_kraken)
  if (length(new_kraken) ==0 || nrow(new_kraken) == 0) return(all_kraken)
  if (length(kraken_compare) == 0) {
    return(rbind(all_kraken, new_kraken))
  }
  ndiff = sapply(lapply(kraken_compare, "[[", "diff_table"), nrow)
  if (sum(ndiff) == 0) {
    return(rbind(all_kraken, 
                 new_kraken[!new_kraken$SampleID %in% all_kraken$SampleID, ]))
  }
  
  kraken_compare = kraken_compare[ndiff>0]

  all_kraken = switch (update_policy,
          "skip" =
            rbind(all_kraken, new_kraken[!new_kraken$SampleID %in% all_kraken$SampleID, ]),
          "replace" =
            rbind(all_kraken[!all_kraken$SampleID %in% new_kraken$SampleID, ], new_kraken),
            ask_user = ask_user_kraken_update(all_kraken = all_kraken,
                                            new_kraken = new_kraken,
                                            kraken_compare = kraken_compare),
          "quit" = quit("no"),
          stop("Invalid choice of kraken update policy")
          )
  return(all_kraken)
}
