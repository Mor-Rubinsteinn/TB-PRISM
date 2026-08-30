#' Read an MTBseq Groups-file sample/group assignment table
#'
#' Skips any leading comment block (lines containing `#`, plus the two
#' lines immediately after the last one, which is MTBseq's Groups-file
#' header layout) before reading the actual `id`/`group` table. Keeps only
#' the first two columns if more are present, and drops rows whose group is
#' `"ungrouped"`. Aborts (via [log_abort()]) if fewer than two columns
#' remain.
#'
#' @param groupfile Path to the MTBseq Groups file to read.
#' @return A data frame with columns `id` and `group`, excluding
#'   `"ungrouped"` rows.
#' @noRd
io_read_group = function(groupfile) {
  x = scan(file = groupfile, what = "", sep = "\n", quiet = T)
  comment_lines = grep("#", x)
  if (length(comment_lines) >0) 
    group = io_read_table(filename = groupfile, header = F, 
                        skip = max(comment_lines)+2) else 
    group = io_read_table(filename = groupfile, header = F)
  if (ncol(group) > 2) group = group[, 1:2]
  if (ncol(group) < 2) {
    log_abort(step_name = "Find clusters", 
              msg = paste("Missing columns in", groupfile))
  }
  colnames(group) = c("id", "group")
  group = group[group$group != "ungrouped", ]
  return(group)
}