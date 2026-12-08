# Helpers for step_remove_sample(): build a precise, config-driven plan of
# exactly what would be deleted or edited for a given set of sample IDs
# (without touching anything), format it for user confirmation, and execute
# it only once confirmed.
#
# Deliberately NOT touched by any of this, by design:
#   - The sample's own project directory (Fastqfiles, MTBseq output,
#     per-project reports, etc.) - only the shared/global master_dir
#     records are removed.
#   - The WHO/local mutation and variant catalogs (local.vcf,
#     local_catalog.tab) - a mutation this sample contributed to the
#     catalog doesn't stop being real just because the sample's own record
#     is removed; other samples may share it. Only the per-sample
#     *association* with mutations (mutations_in_our_samples.tab) is
#     removed, not the catalog entries themselves.
#   - sample_directory.tsv rows are never deleted (see sample_directory.R) -
#     only marked as removed.

#' Compute which rows of a shared table should be kept when removing samples
#'
#' Reads `file` and returns the row-keep/row-drop decision for the given
#' ids, without writing anything. If `id_column` is `NULL`, the file has no
#' header and is matched on its first column (this is `SampleID_ALL`'s
#' format). Returns `NULL` if the file doesn't exist. This is the single
#' source of truth for "which rows match", used by both the dry-run preview
#' ([count_rows_to_remove()]) and the real removal ([remove_sample_rows()]),
#' so the two can never disagree.
#'
#' @param file Path to the table to check.
#' @param ids Character vector of sample IDs being removed.
#' @param id_column Name of the column to match `ids` against, or `NULL`
#'   if the file is headerless and should be matched on its first column.
#' @return `NULL` if `file` doesn't exist. Otherwise a list with `df` (the
#'   file's full contents) and `keep` (a logical vector, one per row of
#'   `df`, `TRUE` for rows that don't match any id in `ids`).
#' @noRd
rows_to_keep = function(file, ids, id_column = NULL) {
  if (!file.exists(file)) return(NULL)
  if (is.null(id_column)) {
    df = io_read_table(file, header = FALSE)
    match_col = df[[1]]
  } else {
    df = io_read_table(file)
    match_col = df[[id_column]]
  }
  list(df = df, keep = !(match_col %in% ids))
}

#' Count how many rows of a shared table would be removed for given sample IDs
#'
#' Locked for the same reason [remove_sample_rows()] below is: without it,
#' the preview count shown for confirmation could be stale relative to
#' what actually gets removed if another process modifies this shared
#' table in between. The removal itself re-derives fresh state under its
#' own lock regardless, so this only affects what the preview displays.
#'
#' @param file Path to the table to check.
#' @param ids Character vector of sample IDs being removed.
#' @param id_column Name of the column to match `ids` against, or `NULL`
#'   if the file is headerless and should be matched on its first column.
#' @return The number of rows that would be removed (`0L` if `file` doesn't
#'   exist).
#' @noRd
count_rows_to_remove = function(file, ids, id_column = NULL) {
  if (!file.exists(file)) return(0L)
  io_with_lock(file, function() {
    x = rows_to_keep(file, ids, id_column)
    if (is.null(x)) return(0L)
    sum(!x$keep)
  })
}

#' Remove every row in a shared table matching one of the given sample IDs
#'
#' Locked, since these are files shared across every project's run. Does
#' nothing if the file doesn't exist.
#'
#' @param file Path to the table to modify.
#' @param ids Character vector of sample IDs being removed.
#' @param id_column Name of the column to match `ids` against, or `NULL`
#'   if the file is headerless and should be matched (and rewritten
#'   headerless) on its first column.
#' @return The number of rows removed (`0L` if `file` doesn't exist or no
#'   rows matched).
#' @noRd
remove_sample_rows = function(file, ids, id_column = NULL) {
  if (!file.exists(file)) return(0L)
  io_with_lock(file, function() {
    x = rows_to_keep(file, ids, id_column)
    n_removed = sum(!x$keep)
    if (n_removed > 0) {
      if (is.null(id_column))
        io_write_tsv(x$df[x$keep, , drop = FALSE], filename = file, col.names = FALSE)
      else
        io_write_tsv(x$df[x$keep, , drop = FALSE], filename = file)
    }
    n_removed
  })
}

#' Build the full removal plan for a set of sample IDs
#'
#' Builds the full removal plan for the given sample IDs: every file that
#' would be deleted, and every shared table that would have rows removed
#' from it (as file/id_column pairs - counts are computed later, from the
#' same [rows_to_keep()] used for the actual removal). Touches nothing.
#' Covers: the sample's resistance-report archive files; per-draft-level
#' Position_Tables/Called files (looked up via each sample's library
#' number, since those files are named `<id>_<lib>...`); each draft
#' level's 0-SNP cluster table; and the cross-run taxa summary,
#' comparative-analysis sample list, cluster table, and sample-mutation
#' table.
#'
#' @param sample_ids Character vector of sample IDs to remove.
#' @param config Named list of pipeline configuration (see
#'   [load_config()]).
#' @return A list with elements `sample_ids` (the input, unchanged),
#'   `files_to_delete` (a unique character vector of file paths), and
#'   `row_removals` (a named list of `list(file, id_column)` pairs
#'   describing which shared tables would have rows removed, and how to
#'   match them).
#' @noRd
find_sample_removal_targets = function(sample_ids, config) {
  files_to_delete = character()
  
  master_dir = config$dirs$master_dir
  # The sample's report in the cross-run resistance archive.
  res_dir = file.path(master_dir, config$dirs$all$resistance)
  for (id in sample_ids) {
    f = file.path(res_dir, sub("ID", id, c(config$filenames$resistance,
                                           config$filenames$resistance_table)))
    files_to_delete = c(files_to_delete, f[file.exists(f)])
  }

  ca_dir = file.path(master_dir, config$dirs$all$comperative_analysis$topdir)
  
  # Looking up library numbers for these samples, needed to find their
  # per-draft-level files (named <id>_<lib>...).
  all_ids_file = file.path(ca_dir, config$filenames$all_sample_ids)
  sample_id_all = if (file.exists(all_ids_file))
    io_read_table(all_ids_file, header = FALSE, col.names = c("id", "lib")) else
    data.frame(id = character(), lib = character())
  idlibs = paste(sample_id_all$id[sample_id_all$id %in% sample_ids],
                 sample_id_all$lib[sample_id_all$id %in% sample_ids], sep = "_")

  # Per-draft-level Position_Tables/Called files, and each level's 0-SNP
  # cluster table (a row removal, since it lists many samples).
  draftdirs = config$dirs$all$comperative_analysis$draftdirs
  row_removals = list()
  for (level in names(draftdirs)) {
    dlevel_dir = file.path(ca_dir, draftdirs[[level]])

    if (length(idlibs) > 0) {
      for (subdir_key in c("pos_tab", "called_varaint", "called_uncovered")) {
        subdir = if (subdir_key == "pos_tab") "Position_Tables" else "Called"
        d = file.path(dlevel_dir, subdir)
        if (!dir.exists(d)) next
        found = io_find_preexist(dir = d, sampleids = idlibs, 
                                 filename_pattern = config$filename_patterns[[subdir_key]],
                                 check_exist = FALSE, true_path = FALSE, step_name = "Remove sample")
        files_to_delete = c(files_to_delete, unlist(found))
      }
    }

    zerosnp_file = file.path(dlevel_dir, "Isogenic_groups", config$filenames$cluster_file)
    row_removals[[paste0("0-SNP cluster table (", level, ")")]] =
      list(file = zerosnp_file, id_column = "id")
  }

  # Cross-run shared tables that list many samples, one row each.
  row_removals[["Taxa summary (all runs)"]] =
    list(file = file.path(master_dir, config$dirs$all$kraken_summary,
                          config$filenames$kraken_summary$summary_all_file),
        id_column = "SampleID")
  row_removals[["Comparative-analysis sample list"]] =
    list(file = all_ids_file, id_column = NULL)
  row_removals[["Cluster table (all runs)"]] =
    list(file = file.path(ca_dir, config$dirs$all$comperative_analysis$Clusters,
                          config$filenames$cluster_file),
        id_column = "id")
  row_removals[["Sample-mutation table"]] =
    list(file = file.path(master_dir, config$dirs$all$resmut_dir,
                          config$filenames$resmut_catalg$mutations2samples),
        id_column = "samplename")

  list(sample_ids = sample_ids,
      files_to_delete = unique(files_to_delete),
      row_removals = row_removals)
}

#' Whether a removal plan actually found anything to do
#'
#' @param plan A removal plan as returned by [find_sample_removal_targets()].
#' @return `TRUE` if `plan` has no files to delete and no rows to remove
#'   from any table; `FALSE` otherwise.
#' @noRd
plan_is_empty = function(plan) {
  if (length(plan$files_to_delete) > 0) return(FALSE)
  for (rr in plan$row_removals) {
    if (count_rows_to_remove(rr$file, plan$sample_ids, rr$id_column) > 0) return(FALSE)
  }
  TRUE
}

#' Format a removal plan as a human-readable confirmation message
#'
#' Formats a removal plan into a human-readable confirmation message,
#' listing every file that would be deleted and every table that would have
#' rows removed, with counts, plus reminders of what is deliberately left
#' untouched (the sample's own project directory, and the mutation/variant
#' catalogs).
#'
#' @param plan A removal plan as returned by [find_sample_removal_targets()].
#' @return A single character string, the full confirmation message.
#' @noRd
describe_removal_plan = function(plan) {
  lines = paste0("Removing sample(s): ", paste(plan$sample_ids, collapse = ", "))
  lines = c(lines, "")

  lines = c(lines, paste0(length(plan$files_to_delete), " file(s) will be permanently deleted:"))
  if (length(plan$files_to_delete) > 0)
    lines = c(lines, paste0("  ", plan$files_to_delete))
  lines = c(lines, "")

  lines = c(lines, "Rows will be removed from:")
  any_rows = FALSE
  for (label in names(plan$row_removals)) {
    rr = plan$row_removals[[label]]
    n = count_rows_to_remove(rr$file, plan$sample_ids, rr$id_column)
    if (n > 0) {
      any_rows = TRUE
      lines = c(lines, paste0("  ", label, " (", rr$file, "): ", n, " row(s)"))
    }
  }
  if (!any_rows) lines = c(lines, "  (none)")
  lines = c(lines, "")

  lines = c(lines, "The sample's own project directory will NOT be touched.")
  lines = c(lines, "The mutation/variant catalogs will NOT be touched.")
  lines = c(lines, "This cannot be undone. Proceed?")
  paste(lines, collapse = "\n")
}

#' Execute a confirmed removal plan
#'
#' Actually deletes the files and removes the rows described in `plan`, and
#' marks the sample as removed in the permanent sample index (see
#' [mark_sample_removed()]). Only called after the user has confirmed. A
#' file that fails to delete is logged as a warning rather than aborting
#' the whole removal.
#'
#' @param plan A removal plan as returned by [find_sample_removal_targets()].
#' @param config Named list of pipeline configuration (see
#'   [load_config()]).
#' @return `NULL`, invisibly (via the implicit result of
#'   [mark_sample_removed()]); called for its side effects of deleting
#'   files, rewriting shared tables, and updating the sample index.
#' @noRd
execute_removal_plan = function(plan, config) {
  for (f in plan$files_to_delete) {
    ok = io_file_remove(f)
    if (!ok) logger::log_warn(paste("Could not delete", f))
  }

  for (label in names(plan$row_removals)) {
    rr = plan$row_removals[[label]]
    remove_sample_rows(rr$file, plan$sample_ids, rr$id_column)
  }

  mark_sample_removed(plan$sample_ids, config)
}
