#' Read a delimited table, stripping leading apostrophes and preserving genuinely-blank cells
#'
#' Wraps [read.delim()] with this codebase's usual conventions
#' (`check.names = FALSE`, `strip.white = TRUE`, `stringsAsFactors = FALSE`),
#' then applies two extra fix-ups: optionally strips a leading `'` from
#' character-column values (e.g. Excel's convention for forcing a numeric-
#' looking value to be read as text), and re-reads the raw file to
#' distinguish cells that are `NA` because they were genuinely empty in the
#' source file from `NA`s [read.delim()] can otherwise introduce - the
#' former are converted back to `""` rather than left as `NA`.
#'
#' @param filename Path to the delimited file to read.
#' @param strip.apostrophe If `TRUE` (default), strip a leading apostrophe
#'   from character-column values.
#' @param sep Field delimiter (default `"\t"`).
#' @param ... Additional arguments passed through to [read.delim()].
#' @return A data frame with the file's contents.
#' @noRd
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

    # skip (when the caller passed one through ... to read.delim() above)
    # must be forwarded to this raw re-scan too - otherwise it includes
    # the leading lines read.delim() itself skipped over, offsetting every
    # row index below by the skip count and making this whole blank-cell
    # fix-up inspect the wrong raw line (either leaving a genuinely-blank
    # cell as NA, or wrongly turning an actually-NA cell into "").
    extra_args = list(...)
    skip = if ("skip" %in% names(extra_args)) extra_args$skip else 0
    flat_df = scan(file = filename, what = "\n", sep = "\n", quiet = T, skip = skip)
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

#' Read a delimited table, or `NULL` if it doesn't exist yet
#'
#' A thin wrapper around [io_read_table()] for global, cross-run summary
#' files (e.g. `Taxa_summary_all.tsv`) that don't exist on a fresh install
#' until the first run creates them - [io_read_table()] itself crashes with
#' a low-level "cannot open the connection" error in that case. Downstream
#' merge helpers for these files (e.g. `update_all_kraken()`) already treat
#' `NULL` as "no previous results".
#'
#' @param filename Path to the delimited file to read.
#' @param ... Additional arguments passed through to [io_read_table()].
#' @return A data.frame with the file's contents, or `NULL` if `filename`
#'   doesn't exist.
#' @noRd
io_read_table_or_null = function(filename, ...) {
  if (!file.exists(filename)) return(NULL)
  io_read_table(filename, ...)
}
