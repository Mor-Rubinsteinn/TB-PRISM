#' Delete the temporary MTBseq comparative-analysis output files created under one run's stamp
#'
#' MTBseq's comparative-analysis (Groups/Amend) step writes files named with
#' a per-run project-name stamp under `draftdir`; once the resulting distance
#' matrix has been read and validated by the caller, those intermediate
#' files are no longer needed and are removed here. Searches every
#' subdirectory of `draftdir` except `Groups` (which holds the group
#' definition files, not per-run output) for filenames starting with
#' `stamp`, via [io_list_input_files()].
#'
#' @param draftdir MTBseq comparative-analysis draft directory to search.
#' @param stamp The run-specific filename prefix (stamp) whose files should
#'   be deleted.
#' @return The result of [file.remove()] (a logical vector), called for its
#'   side effect of deleting the matched files.
#' @noRd
io_remove_temp_ca_files = function(draftdir, stamp) {
  dirs = list.dirs(draftdir)
  dirs = dirs[basename(dirs) != "Groups"]
  l = io_list_input_files(dirs, patterns = paste0("^", stamp), 
                          step_name = "Find clusters")
  file.remove(l)
}

