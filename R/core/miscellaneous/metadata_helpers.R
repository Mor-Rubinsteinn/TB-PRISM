

#' Reorder a results table to match a given sample order, verifying row counts
#'
#' Orders the table of results from some analysis to match the order of
#' samples in `sampleid`. Every sample ID in `sampleid` must have exactly
#' `ntimes` matching rows in `result_table` (matched by ID as a token
#' bounded by non-alphanumeric characters), and every one of those rows'
#' associated library number must also match; otherwise nothing is
#' reordered and `NULL` is returned instead.
#'
#' @param result_table A data.frame of results, with an `id_column` column
#'   whose values embed both the sample ID and library number.
#' @param id_column Name of the column in `result_table` to match IDs
#'   (and library numbers) against.
#' @param sampleid A data.frame with columns `ID` and `LibNumber`, giving
#'   the desired sample order.
#' @param ntimes Exact number of matching rows each sample ID must have in
#'   `result_table`.
#' @return `result_table` reordered (and with `id_column` overwritten to
#'   the plain sample IDs) to match `sampleid`'s order, or `NULL` if the
#'   row-count/library-number check fails.
#' @noRd
order_by_sampleid = function(result_table, id_column, sampleid, ntimes) {
  id_ind = lapply(sampleid$ID, function(id)
    grep(paste0("^", id, "[^A-Z0-9a-z]"), result_table[[id_column]]))
  lib_ind = lapply(sampleid$LibNumber, function(lib)
    grep(paste0("[^A-Z0-9a-z]", lib,  "[^A-Z0-9a-z]"), result_table[[id_column]]))
  x = all(sapply(id_ind, length) == ntimes)
  if (x) {
    x = sapply(seq_len(length(lib_ind)), function(i)
      all(lib_ind[[i]] %in% id_ind[[i]]))
    if (all(x)) {
      id_ind = unlist(id_ind)
      result_table = result_table[id_ind, ]
      result_table[[id_column]] = sampleid$ID
      return(result_table)
    }
  }
  return(NULL)
}


#' Match and reorder a list of files to a vector of sample IDs
#'
#' Checks that each ID has one matching file in `filelist` (matched as a
#' token at the start of the basename, bounded by a non-alphanumeric
#' character), then returns just the matched files, ordered and named by
#' ID.
#'
#' @param ID Character vector of sample IDs to match.
#' @param filelist Character vector of file paths to search.
#' @param mustall If `TRUE`, errors when any ID has zero matching files;
#'   if `FALSE`, an ID with zero matches is simply left out of the result.
#'   Either way, an ID matching more than one file is always an error.
#' @return `filelist`, filtered and reordered to one file per matched ID,
#'   named by that ID.
#' @noRd
sort_files_by_id = function(ID, filelist, mustall = FALSE) {
  ind = lapply(ID, function(id) 
    grep(paste0("^", id, "[^A-Za-z0-9]"), basename(filelist)))
  if (!all(sapply(ind, length) == 1)) {
    dirs = unique(dirname(filelist))
    x = sapply(ind, length) ==0
    if (any(x) & mustall)
      stop(paste(paste(ID[x], 
                       "have no files in", 
                       paste(dirs, collapse = "\n")), collapse = "\n"))
    x = sapply(ind, length) >1
    if (any(x))
      stop(paste(paste(ID[x], 
                       "have more than one file in", 
                       paste(dirs, collapse = "\n")), collapse = "\n"))
  }
  filelist = filelist[unlist(ind)]
  names(filelist) = ID[sapply(ind, length) ==1]
  return(filelist)
}

#' Find the row index(es) matching each ID in a table's ID column
#'
#' @param ID Character vector of IDs to look up.
#' @param df A data.frame to search.
#' @param id_column Name of the column in `df` to match `ID` against.
#' @param must1 If `TRUE`, errors when any ID matches more than one row.
#' @param mustall If `TRUE`, errors when any ID matches zero rows.
#' @param IDname Human-readable label for `ID`, used in error messages
#'   (e.g. `"sample ID"`).
#' @return A list, parallel to `ID`, of integer vectors of matching row
#'   indices in `df` (possibly empty, or with more than one element,
#'   depending on `mustall`/`must1`).
#' @noRd
find_id_in_table = function(ID,
                            df, 
                            id_column, 
                            must1 = TRUE, 
                            mustall = TRUE,
                            IDname = "ID") {
  
  ind = lapply(ID, function(id) which(df[[id_column]] == id))
  
  # If all IDs must be present
  if (mustall & any(sapply(ind, length) == 0))
    stop(paste0("some, ", IDname, "s,  match no ", id_column))
  # If an ID is not allowd to have more than one match
  if (must1 & any(sapply(ind, length) >1))
    stop(paste0("some, ", IDname, "s,  match more than one ", id_column))
  return(ind)
}
