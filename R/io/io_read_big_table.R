io_read_big_table = function(filename, 
                             n_cores=1, 
                             strip.apostrophe = T, 
                             select = NULL,
                             colClasses = "numeric" ,...) {
  if (!is.null(select)) {
    df = tryCatch(
      data.table::fread(
        filename,
        sep = "\t",             # delimiter (auto-detected if omitted)
        header = TRUE,
        nThread = n_cores,             # parallel reading
        colClasses = colClasses,  # force types if autodetect misbehaves
        check.names = F, 
        strip.white = T, 
        stringsAsFactors = F,
        select = select,
        ...),
      error = function(e) NULL)
    
    if (is.null(df))
      # Sometimes colClasses
      df = tryCatch(
        data.table::fread(
          filename,
          sep = "\t",             # delimiter (auto-detected if omitted)
          header = TRUE,
          nThread = n_cores,             # parallel reading
          check.names = F, 
          strip.white = T, 
          stringsAsFactors = F,
          select = select,
          ...),
        error = function(e) NULL)
  } else {
    df = tryCatch(
      data.table::fread(
        filename,
        sep = "\t",             # delimiter (auto-detected if omitted)
        header = TRUE,
        nThread = n_cores,             # parallel reading
        colClasses = colClasses,  # force types if autodetect misbehaves
        check.names = F, 
        strip.white = T, 
        stringsAsFactors = F,
        ...),
      error = function(e) NULL)
    
    if (is.null(df))
      df = tryCatch(
        data.table::fread(
          filename,
          sep = "\t",             # delimiter (auto-detected if omitted)
          header = TRUE,
          nThread = n_cores,             # parallel reading
          check.names = F, 
          strip.white = T, 
          stringsAsFactors = F,
          ...),
        error = function(e) NULL)
    
  }

  # If data.table::fread fails, reading using the slow io_read_table function
  if (is.null(df))
    df = io_read_table(filename, ...) else {
      # strip.apostrophe is already the default of io_read_table, so we only 
      # need to apply it if data.table::fread succeeded 
      if (strip.apostrophe)
        for (i in which(sapply(df, class) == "character"))
          df[[i]] = gsub("^'", "", df[[i]])
    }
  
  return(df)
}
