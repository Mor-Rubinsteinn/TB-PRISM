
# Adding new samples to the table of all previous results.
# For samples that already exist in the table of all previous results,
# replacing the old results with new ones
# The argument 'by' is the name of the column that contains the sample id.
add_and_replace_in_table = function(all_results, new_results, by) {
  x = all_results[[by]] %in% new_results[[by]]
  if (length(x) >0)
    all_results = all_results[!x, ]
  rbind(all_results, new_results)
}
