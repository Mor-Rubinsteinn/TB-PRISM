# Writing content to `filename` while keeping a dated backup copy
# alongside it, and pruning old backups once they exceed max_backups.
# write_fn is called exactly once, with a temp path in the same directory
# as filename; it must write the complete content to that path (e.g.
# io_write_tsv(df, filename = path), or a series of writeLines() calls).
# Writing once and copying the result to the backup path (rather than
# calling write_fn() a second time) keeps the two files byte-identical and
# avoids redoing any work write_fn does to produce the content.
#' Write content to `filename` while keeping a dated backup copy, pruning old backups
#'
#' Shared machinery behind the pipeline's report/table writers
#' ([io_write_id_report()], [io_write_res_report()], [io_update_table()]):
#' `write_fn` is called exactly once, with a `<filename>.tmp` path in the
#' same directory as `filename`, and must write the complete content to
#' that path (e.g. `io_write_tsv(df, filename = path)`, or a series of
#' `writeLines()` calls). The temp file is then copied to a dated backup
#' path (`<stem>_<YYYY-MM-DD>.<ext>`, or a timestamped path down to the
#' second if a same-day backup already exists) before being renamed onto
#' `filename` itself. Writing once and copying the result to the backup
#' path - rather than calling `write_fn()` a second time - keeps the two
#' files byte-identical and avoids redoing any work `write_fn` does to
#' produce the content. Old backups are then pruned via
#' [io_prune_backups()]. `filename`'s parent directory is created if it
#' doesn't already exist.
#'
#' Note the temp file uses a fixed name (`<filename>.tmp`), not a unique
#' [tempfile()], so this function alone doesn't guard against two
#' concurrent writers targeting the same `filename` - callers writing a
#' shared file from multiple pipeline runs should serialize with
#' [io_with_lock()].
#'
#' @param write_fn A function taking one argument (a temp file path) that
#'   writes the complete content to be saved.
#' @param filename Path the content should end up at; also determines the
#'   backup file naming (`dirname(filename)`, `basename(filename)`'s stem
#'   and extension).
#' @param max_backups Backup-pruning policy passed through to
#'   [io_prune_backups()] (default keeps backups under a 3,000,000-byte
#'   total in the directory).
#' @return The path of the file written (`filename`), invisibly.
#' @noRd
io_write_with_backup = function(write_fn, filename,
                                max_backups = list(dir_size = 3000000)) {
  if (!dir.exists(dirname(filename)))
    dir.create(dirname(filename), recursive = TRUE)

  tmpfile = paste0(filename, ".tmp")
  write_fn(tmpfile)

  curr_date = format(Sys.Date(), "%Y-%m-%d_%Z")
  stem = tools::file_path_sans_ext(basename(filename))
  ext = tools::file_ext(filename)
  backupfile = file.path(dirname(filename), paste0(stem, "_", curr_date, ".", ext))
  if (file.exists(backupfile)) {
    curr_time = format(Sys.time(), "%Y-%m-%d_%H-%M-%S_%Z")
    backupfile = file.path(dirname(filename), paste0(stem, "_", curr_time, ".", ext))
  }
  file.copy(tmpfile, backupfile)
  file.rename(tmpfile, filename)

  io_prune_backups(filename, max_backups = max_backups)
  invisible(filename)
}

# Removing old backups of `filename` (named stem_<timestamp>.ext,
# alongside it) once they exceed max_backups. dirname(filename) can be a
# directory shared with other tracked tables/reports (or unrelated files)
# - only files matching THIS file's own backup-naming pattern are
# eligible for pruning, so nothing else sitting in that directory is ever
# touched.
#' Remove old backups of `filename` once they exceed a size or count limit
#'
#' Finds files in `dirname(filename)` whose name matches this file's own
#' backup-naming pattern (`<stem>_...` prefix, `.<ext>` suffix, as produced
#' by [io_write_with_backup()]) - `dirname(filename)` can be a directory
#' shared with other tracked tables/reports (or unrelated files), so only
#' files matching THIS file's own pattern are ever eligible for pruning.
#' Candidates are sorted newest-first by change time, then trimmed according
#' to whichever policy keys are present in `max_backups`: `dir_size` removes
#' the oldest backups once their cumulative size exceeds the given number of
#' bytes, and `n_files` removes the oldest backups once their count exceeds
#' the given number. Both can be set at once, in which case both limits are
#' enforced (in that order).
#'
#' @param filename Path whose backups (in the same directory) should be
#'   pruned.
#' @param max_backups Named list of pruning policy limits; recognized names
#'   are `dir_size` (total bytes) and `n_files` (file count). `NULL`
#'   disables pruning entirely.
#' @return `NULL`, invisibly.
#' @noRd
io_prune_backups = function(filename, max_backups) {
  if (is.null(max_backups)) return(invisible(NULL))

  stem = tools::file_path_sans_ext(basename(filename))
  ext = tools::file_ext(filename)
  dirinfo = fs::dir_info(dirname(filename))
  backup_names = basename(dirinfo$path)
  is_backup = startsWith(backup_names, paste0(stem, "_")) &
    endsWith(backup_names, paste0(".", ext))
  dirinfo = dirinfo[is_backup, ]
  dirinfo = dirinfo[order(dirinfo$change_time, decreasing = TRUE), ]

  if ("dir_size" %in% names(max_backups)) {
    dirsize = sum(dirinfo$size)
    if (dirsize > max_backups$dir_size) {
      i = suppressWarnings(min(which(cumsum(dirinfo$size) > max_backups$dir_size)))
      if (i <= nrow(dirinfo)) {
        file.remove(dirinfo$path[i:nrow(dirinfo)])
        dirinfo = dirinfo[seq_len(i-1), ]
      }
    }
  }
  if ("n_files" %in% names(max_backups)) {
    if (nrow(dirinfo) > max_backups$n_files)
      file.remove(dirinfo$path[max_backups$n_files:nrow(dirinfo)])
  }
  invisible(NULL)
}
