#' Append newly-registered samples to the permanent sample location index
#'
#' Records where each newly-registered sample's data lives, in a permanent,
#' cross-run index (`master_dir/Sample_directory/sample_directory.tsv`):
#' `ID`, `LibNumber`, the project directory it was registered under, the
#' date it was added, and a `"removed"` column (see [mark_sample_removed()]
#' below). Rows are never deleted from this table by anything in the
#' pipeline, including the sample-removal step - it always answers "which
#' project was this sample part of, and is it still active", regardless of
#' what has since happened to the sample's data anywhere else. Locked
#' because it is shared across every project's run, like the other
#' cross-run tables in `master_dir`. Re-running this for the same project
#' doesn't create duplicate rows: only `(ID, project_dir)` combinations not
#' already present are appended.
#'
#' @param metadata A data.frame with columns `ID` and `LibNumber`, the
#'   samples to register.
#' @param project_dir Path to the project directory these samples were
#'   registered under.
#' @param config Named list of pipeline configuration (see
#'   [load_config()]).
#' @return `NULL`, invisibly (via the implicit result of [io_with_lock()]);
#'   called for its side effect of writing/appending to the sample-location
#'   index file.
#' @noRd
record_sample_directory = function(metadata, project_dir, config) {
  index_dir = file.path(config$dirs$master_dir, config$dirs$all$sample_directory)
  io_create_dirs(index_dir)
  index_dir = normalizePath(index_dir)
  index_file = file.path(index_dir, config$filenames$sample_directory)

  new_entries = data.frame(
    ID = metadata$ID,
    LibNumber = metadata$LibNumber,
    project_dir = normalizePath(project_dir),
    date_added = as.character(Sys.Date()),
    removed = "",
    stringsAsFactors = FALSE
  )

  io_with_lock(index_file, function() {
    if (file.exists(index_file)) {
      existing = io_read_table(index_file)
      # Only append entries for (ID, project_dir) combinations not already
      # recorded, so re-running this step for the same project doesn't
      # create duplicate rows.
      is_new = !paste(new_entries$ID, new_entries$project_dir) %in%
        paste(existing$ID, existing$project_dir)
      to_add = new_entries[is_new, ]
      if (nrow(to_add) > 0)
        io_write_tsv(to_add, filename = index_file, append = TRUE, col.names = FALSE)
    } else {
      io_write_tsv(new_entries, filename = index_file, append = FALSE)
    }
  })
}

#' Mark given sample IDs as removed in the permanent sample location index
#'
#' Marks existing rows for the given sample IDs as `"removed"` in the
#' permanent sample index - the row itself is never deleted (see
#' [record_sample_directory()] above), only this column is updated, so the
#' index always shows both that a sample once existed and that it was later
#' removed from the shared/global records. Also normalizes any blank
#' `"removed"` value back to `""` before writing: an empty value round-trips
#' through [io_write_tsv()]/[io_read_table()] as `NA` (`write.table()`
#' writes an empty string as a blank field, and `read.table()` then reads a
#' blank field back as `NA`), so without this normalization a "not yet
#' removed" row would turn into the literal text `"NA"` the next time this
#' file is written.
#'
#' @param sample_ids Character vector of sample IDs to mark as removed.
#' @param config Named list of pipeline configuration (see
#'   [load_config()]).
#' @return `NULL`, invisibly. Does nothing (also invisibly `NULL`) if the
#'   index file doesn't exist yet.
#' @noRd
mark_sample_removed = function(sample_ids, config) {
  index_dir = file.path(config$dirs$master_dir, config$dirs$all$sample_directory)
  index_file = file.path(index_dir, config$filenames$sample_directory)
  if (!file.exists(index_file)) return(invisible(NULL))
  index_file = normalizePath(index_file)

  io_with_lock(index_file, function() {
    existing = io_read_table(index_file)
    if (!"removed" %in% names(existing)) existing$removed = ""
    # An empty "removed" value round-trips through io_write_tsv()/
    # io_read_table() as NA, not "" - write.table() (quote = FALSE, the
    # default) writes an empty string as a blank field, and read.table()
    # then reads a blank field back as NA. Normalizing here keeps "not yet
    # removed" rows correctly blank rather than turning into the literal
    # text "NA" the next time this file is written.
    existing$removed[is.na(existing$removed)] = ""
    existing$removed[existing$ID %in% sample_ids] = "removed"
    io_write_tsv(existing, filename = index_file, append = FALSE)
  })
  invisible(NULL)
}
