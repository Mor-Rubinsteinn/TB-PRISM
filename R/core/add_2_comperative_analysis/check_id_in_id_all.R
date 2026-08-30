#' Filter a sample list down to samples present in the master comparative-analysis list
#'
#' A sample can be excluded from comparative analysis upstream (e.g. it
#' failed the coverage-depth filter in `step_add_2_comparative_analysis()`).
#' This drops any such sample from `sample_id` before clustering is
#' attempted on it, logging a warning either way: if some but not all
#' samples are missing, the run continues without them; if none are
#' present, an empty result is returned so the calling step can exit early.
#'
#' @param sample_id A data.frame with an `id` column, the samples to check.
#' @param sample_id_all A data.frame with an `id` column, the master list
#'   of all samples currently in comparative analysis.
#' @return `sample_id`, filtered down to rows whose `id` appears in
#'   `sample_id_all$id` (possibly zero rows).
#' @noRd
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