io_update_table = function(df, filename, 
                           max_backups = list(dir_size = 3000000),
                           ...) {
  
  if (!dir.exists(dirname(filename)))
    dir.create(dirname(filename), recursive = T)
  
  io_write_tsv(df, filename = filename, ...)
  curr_date = format(Sys.Date(), "%Y-%m-%d_%Z")
  newfilename <- paste0(
    tools::file_path_sans_ext(filename),
    "_", curr_date,
    ".", tools::file_ext(filename)
  )
  if (file.exists(newfilename)) {
    curr_time = format(Sys.time(), "%Y-%m-%d_%H-%M-%S_%Z")
    newfilename = sub(curr_date, curr_time, newfilename)
  }
  io_write_tsv(df, filename = newfilename, ...)

  # If this table's own backups have piled up, removing the old ones.
  # dirname(filename) can be a directory shared with other tracked tables
  # (or unrelated files) - only files matching THIS table's backup-naming
  # pattern (stem_<timestamp>.ext) are eligible for pruning, so an
  # unrelated file sitting in the same directory is never touched.
  if (!is.null(max_backups)) {
    stem = tools::file_path_sans_ext(basename(filename))
    ext = tools::file_ext(filename)
    dirinfo = fs::dir_info(dirname(filename))
    backup_names = basename(dirinfo$path)
    is_backup = startsWith(backup_names, paste0(stem, "_")) &
      endsWith(backup_names, paste0(".", ext))
    dirinfo = dirinfo[is_backup, ]
    dirinfo = dirinfo[order(dirinfo$change_time, decreasing = T), ]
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
  }
}
