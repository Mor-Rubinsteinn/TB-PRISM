update_all_kraken = function(new_kraken, 
                             all_kraken,
                             kraken_compare, 
                             update_policy) {
  if (length(all_kraken) ==0 || nrow(all_kraken) == 0) return(new_kraken)
  if (length(new_kraken) ==0 || nrow(new_kraken) == 0) return(all_kraken)
  if (length(kraken_compare)== 0) {
    return(rbind(all_kraken, new_kraken))
  }
  all_kraken = switch (update_policy, 
          "skip" = 
            rbind(all_kraken, new_kraken[!new_kraken$SampleID %in% all_kraken$SampleID, ]), 
          "replace" = 
            rbind(all_kraken[!all_kraken$SampleID %in% new_kraken$SampleID, ], new_kraken), 
          "ask_user_all" = ui_kraken_update_ask_user(
            new_kraken, 
            all_new_kraken,
            kraken_compare,
            all = TRUE),
          "ask_user_onebyone" = ui_kraken_update_ask_user(
            new_kraken, 
            all_kraken,
            kraken_compare, 
            all = FALSE),
          "quit" = quit("no"),
          stop("Invalid choice of kraken update policy")
          )
  return(all_kraken)
}
