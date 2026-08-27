io_read_big_table = function(filename,
                             n_cores=1,
                             strip.apostrophe = T,
                             select = NULL,
                             colClasses = "numeric", ...) {

  try_fread = function(colClasses = NULL) {
    tryCatch(
      data.table::fread(
        filename,
        sep = "\t",             # delimiter (auto-detected if omitted)
        header = TRUE,
        nThread = n_cores,             # parallel reading
        colClasses = colClasses,  # force types if autodetect misbehaves; NULL = auto-detect
        check.names = F,
        strip.white = T,
        stringsAsFactors = F,
        select = select,  # NULL = read all columns
        ...),
      error = function(e) {
        logger::log_warn(paste0(
          "data.table::fread() failed reading ", filename,
          if (!is.null(colClasses)) " with colClasses forced" else " without colClasses",
          ": ", conditionMessage(e)))
        NULL
      })
  }

  # colClasses can force a type mismatch fread's own auto-detection
  # wouldn't have hit; retrying without it before falling all the way back
  # to the much slower io_read_table().
  df = try_fread(colClasses = colClasses)
  if (is.null(df))
    df = try_fread(colClasses = NULL)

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
