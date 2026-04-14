io_write_table <- function(df, filename, ...) {
  write.table(
    x = df,
    file = filename,
    quote = FALSE,
    sep = "\t",
    row.names = FALSE,
    ...
  )
}