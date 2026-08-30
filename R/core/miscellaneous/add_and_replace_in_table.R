
#' Add new results to a results table, replacing any pre-existing rows for the same ID
#'
#' Adding new samples to the table of all previous results. For samples
#' that already exist in the table of all previous results, replaces the
#' old results with the new ones (rather than keeping both).
#'
#' @param all_results A data.frame of previous results, with an ID column
#'   named `by`.
#' @param new_results A data.frame of new results, with the same `by`
#'   column.
#' @param by Name of the column that contains the sample ID, used to
#'   detect which rows of `all_results` are superseded by `new_results`.
#' @return `all_results` with any rows matching an ID in `new_results`
#'   removed, and `new_results` appended.
#' @noRd
add_and_replace_in_table = function(all_results, new_results, by) {
  x = all_results[[by]] %in% new_results[[by]]
  all_results = all_results[!x, ]
  rbind(all_results, new_results)
}
