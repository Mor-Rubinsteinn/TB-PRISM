io_update_table = function(df, filename,
                           max_backups = list(dir_size = 3000000),
                           ...) {
  io_write_with_backup(
    write_fn = function(path) io_write_tsv(df, filename = path, ...),
    filename = filename,
    max_backups = max_backups
  )
  invisible(df)
}
