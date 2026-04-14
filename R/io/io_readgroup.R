io_readgroup = function(groupfile) {
  x = scan(file = groupfile, what = "", sep = "\n", quiet = T)
  group = io_read_table(filename = groupfile, header = F, 
                        skip = max(grep("#", x))+2)
  if (ncol(group) > 2) group = group[, 1:2]
  if (ncol(group) < 2) {
    stop(paste("Missing columns in", groupfile))
    quit()
  }
  colnames(group) = c("id", "group")
  group = group[group$group != "ungrouped", ]
  return(group)
}