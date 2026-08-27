# Writing content to `filename` while keeping a dated backup copy
# alongside it, and pruning old backups once they exceed max_backups.
# write_fn is called exactly once, with a temp path in the same directory
# as filename; it must write the complete content to that path (e.g.
# io_write_tsv(df, filename = path), or a series of writeLines() calls).
# Writing once and copying the result to the backup path (rather than
# calling write_fn() a second time) keeps the two files byte-identical and
# avoids redoing any work write_fn does to produce the content.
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
