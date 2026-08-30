#' Write a data frame to a shared TSV table, keeping a dated backup
#'
#' Thin wrapper combining [io_write_tsv()] (as the write function) with
#' [io_write_with_backup()], for the cumulative/catalog tables the pipeline
#' updates across runs (e.g. sample catalogs, cluster tables) - see
#' [io_write_with_backup()] for why a dated backup is kept and old backups
#' pruned.
#'
#' @param df Data frame to write.
#' @param filename Path of the table to write/update.
#' @param max_backups Backup-pruning policy passed through to
#'   [io_write_with_backup()] (default keeps backups under a 3,000,000-byte
#'   total).
#' @param ... Additional arguments passed through to [io_write_tsv()].
#' @return `df`, invisibly.
#' @noRd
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
