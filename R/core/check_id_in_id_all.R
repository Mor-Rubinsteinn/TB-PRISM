check_id_in_id_all = function(sample_id, 
                              sample_id_all) {
  if (!all(sample_id$id %in% sample_id_all$id)) {
    if (!any(sample_id$id %in% sample_id_all$id)) {
      msg = paste("None of the new samples was added to comparative analysis.", 
                  "Exiting step Finding clusters", sep = "\n")
      logger::log_warn(msg)
      return(sample_id[0, ])
    } else {
      missing = setdiff(sample_id$id, sample_id_all$id)
      msg = paste0("\nThese samples were not added to comparative analysis", 
                   " and will not be included in the analysis:\n", 
                   paste(missing, collapse = ", "), " !!!", 
                   "\nContinuing without these samples.")
      logger::log_warn(msg)
      sample_id = sample_id[sample_id$id %in% sample_id_all$id, ]
    }
  }
  return(sample_id)
}