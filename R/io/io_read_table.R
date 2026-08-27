io_read_table = function(filename, strip.apostrophe = T, 
                          sep = "\t", ...) {
  df = read.delim(filename, check.names = F, strip.white = T, 
                  stringsAsFactors = F, sep = sep, ...)  
  if (strip.apostrophe)
    for (i in which(sapply(df, class) == "character"))
      df[[i]] = gsub("^'", "", df[[i]])
  
  
  # NA which were produced by empty cells will be converted to empty character string
  na = is.na(df)
  if (any(na)) {
    na = which(na, arr.ind = T)
    
    flat_df = scan(file = filename, what = "\n", sep = "\n", quiet = T)
    list_df = strsplit(flat_df, split = sep)
    x = sapply(list_df, function(x) suppressWarnings(all(x == names(df))))
    list_df = list_df[!x]
    for (i in seq_len(nrow(na))) {
      i_row = na[i, "row"]
      i_col = na[i, "col"]
      if (length(list_df[[i_row]]) < i_col || list_df[[i_row]][i_col] == "")
        df[i_row, i_col] = ""
    }
  }
  
  return(df)
}
