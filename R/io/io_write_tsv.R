#' Write a data frame as a tab-separated file, atomically unless appending
#'
#' When `append = FALSE` (the default, overwriting the whole file), writes
#' to a temp file in the same directory as `filename` and renames it over
#' the target: [file.rename()] is atomic on the same filesystem, so a
#' process killed mid-write can never leave a truncated/corrupted file at
#' `filename`. When `append = TRUE`, writes directly to `filename` via
#' [write.table()] since there's no equivalent atomic way to append.
#'
#' @param df Data frame (or matrix) to write.
#' @param filename Path to write to.
#' @param quote Passed to [write.table()]; if `FALSE` (default), values
#'   aren't quoted.
#' @param sep Field delimiter (default `"\t"`).
#' @param row.names Passed to [write.table()]; if `FALSE` (default), row
#'   names aren't written.
#' @param append If `TRUE`, append to the existing file instead of
#'   atomically overwriting it (default `FALSE`).
#' @param ... Additional arguments passed through to [write.table()].
#' @return The path of the file written (`filename`), invisibly.
#' @noRd
io_write_tsv <- function(df,
                         filename,
                         quote = FALSE,
                         sep = "\t",
                         row.names = FALSE,
                         append = FALSE,
                         ...) {
  if (append) {
    write.table(
      x = df,
      file = filename,
      quote = quote,
      sep = sep,
      row.names = row.names,
      append = TRUE,
      ...
    )
    return(invisible(filename))
  }

  # Writing to a temp file in the same directory and renaming over the
  # target: rename() is atomic on the same filesystem, so a process killed
  # mid-write can never leave a truncated/corrupted file at `filename`.
  tmpfile = tempfile(pattern = paste0(".", basename(filename), "."),
                     tmpdir = dirname(filename))
  write.table(
    x = df,
    file = tmpfile,
    quote = quote,
    sep = sep,
    row.names = row.names,
    append = FALSE,
    ...
  )
  file.rename(tmpfile, filename)
  invisible(filename)
}
