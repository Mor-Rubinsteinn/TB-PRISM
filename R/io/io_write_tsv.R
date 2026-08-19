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
