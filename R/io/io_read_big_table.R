#' Read a large tab-separated table quickly, with fallbacks for parse failures
#'
#' Tries `data.table::fread()` first (much faster than [io_read_table()] on
#' large files), first with `colClasses` forced as given, then - since a
#' forced `colClasses` can trigger a type mismatch that `fread`'s own
#' auto-detection wouldn't have hit - retried once more with
#' `colClasses = NULL` (auto-detect). If both `fread` attempts fail, falls
#' all the way back to the much slower but more permissive
#' [io_read_table()]. `strip.apostrophe` (stripping a leading `'` from
#' character columns, e.g. Excel's convention for forcing text) is applied
#' manually when `fread` succeeds, since it's already `io_read_table()`'s
#' own default behavior when that fallback is used instead.
#'
#' @param filename Path to the tab-separated file to read.
#' @param n_cores Number of threads to pass to `fread`'s `nThread` (default
#'   `1`).
#' @param strip.apostrophe If `TRUE` (default), strip a leading apostrophe
#'   from character-column values when read via `fread`.
#' @param select Optional column selection passed through to `fread`;
#'   `NULL` (default) reads all columns.
#' @param colClasses Column classes to force on the first `fread` attempt
#'   (default `"numeric"`); `NULL` lets `fread` auto-detect.
#' @param ... Additional arguments passed through to `fread` (and, on
#'   fallback, to [io_read_table()]).
#' @return A data frame (or `data.table`) with the file's contents.
#' @noRd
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
