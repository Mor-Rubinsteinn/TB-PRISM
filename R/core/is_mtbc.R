is_mtbc = function(metadata,
                   kraken_summary,
                   kraken_cutoffs) {
  
  kraken_summary = id_in_kraken_summary(metadata,
                                  kraken_summary)
  
  failed = rep("", nrow(metadata))
  x = check_annotations(kraken_summary, kraken_cutoffs)
  x$failed = sub("^ +", "", x$failed)
  return(x)
}