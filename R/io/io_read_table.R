io_read_table = function(filename, strip.apostrophe = T, ...) {
  df = read.delim(filename, check.names = F, strip.white = T, stringsAsFactors = F, ...)  
  if (strip.apostrophe)
    for (i in which(sapply(df, class) == "character"))
      df[[i]] = gsub("^'", "", df[[i]])
  return(df)
}
