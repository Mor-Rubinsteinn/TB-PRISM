update_all_kraken = function(new_kraken,
                             all_kraken,
                             kraken_compare,
                             update_policy) {
  if (length(all_kraken) ==0 || nrow(all_kraken) == 0) return(new_kraken)
  if (length(new_kraken) ==0 || nrow(new_kraken) == 0) return(all_kraken)
  ndiff = sapply(lapply(kraken_compare, "[[", "diff_table"), nrow)
  if (sum(ndiff)== 0) {
    return(rbind(all_kraken, new_kraken))
  }
  kraken_compare = kraken_compare[ndiff>0]

  all_kraken = switch (update_policy,
          "skip" =
            rbind(all_kraken, new_kraken[!new_kraken$SampleID %in% all_kraken$SampleID, ]),
          "replace" =
            rbind(all_kraken[!all_kraken$SampleID %in% new_kraken$SampleID, ], new_kraken),
          # "ask_user_all" = ask_user_kraken_update(
          #   new_kraken,
          #   all_kraken,
          #   kraken_compare,
          #   all = TRUE),
          # "ask_user_onebyone" = ask_user_kraken_update(
          #   new_kraken,
          #   all_kraken,
          #   kraken_compare,
          #   all = FALSE),
          ask_user = ask_user_kraken_update(all_kraken = all_kraken,
                                            new_kraken = new_kraken,
                                            kraken_compare = kraken_compare),
          "quit" = quit("no"),
          stop("Invalid choice of kraken update policy")
          )
  return(all_kraken)
}
