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