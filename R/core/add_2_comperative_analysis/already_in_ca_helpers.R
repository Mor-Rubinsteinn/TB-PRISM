#' Check which samples already have files in the comparative-analysis directory
#'
#' For each sample in `metadata`, checks (in order: position table, then
#' called-variant, then called-uncovered) whether a matching file already
#' exists in the full-genome comparative-analysis directories. If so,
#' resolves that file to its true origin directory (usually the
#' comparative-analysis copy is a symbolic link back to the sample's
#' project directory) via `normalizePath()`, and logs a human-readable
#' summary of what was found (see [announce_prev_results()]).
#'
#' @param metadata A data.frame with an `ID` column, the samples being
#'   added to comparative analysis.
#' @param dirs Character vector of comparative-analysis directories to
#'   check, named so that `dirs["Position_Tables"]` and `dirs["Called"]`
#'   resolve to the position-table and called-files directories
#'   respectively.
#' @param patterns A list of file-name patterns, used elements
#'   `pos_tab`, `called_varaint`, and `called_uncovered`.
#' @return A named list, keyed by sample ID, of the origin directory found
#'   for each sample that already has matching files. Samples with no
#'   match are omitted.
#' @noRd
check_if_already_in_ca = function(metadata,
                                  dirs,
                                  patterns) {
  names(dirs) = basename(dirs)

  # Getting the directory with previous sequencing of the current samples
  prev_dir = lapply(metadata$ID, function(id) {
    pos_tab_preexist = io_find_preexist(dir = dirs["Position_Tables"],
                                        sampleids = id,
                                        filename_pattern = patterns$pos_tab, 
                                        step_name =  "Comparative analysis")[[1]]
    if (length(pos_tab_preexist) > 0) {
      pos_tab_preexist = normalizePath(pos_tab_preexist)
      pos_tab_dir = dirname(dirname(pos_tab_preexist))
      return(pos_tab_dir)
    }
     
    variant_preexist = io_find_preexist(dir = dirs["Called"],
                                        sampleids = id,
                                        filename_pattern = patterns$called_varaint, 
                                        step_name =  "Comparative analysis")[[1]]
    if (length(variant_preexist) > 0) {
      variant_preexist = normalizePath(variant_preexist)
      variant_dir = dirname(dirname(variant_preexist))
      return(variant_dir)
    }
    
    uncovered_preexist = io_find_preexist(dir = dirs["Called"],
                                        sampleids = id,
                                        filename_pattern = patterns$called_uncovered,
                                        step_name =  "Comparative analysis")[[1]]
    if (length(uncovered_preexist) > 0) {
      uncovered_preexist = normalizePath(uncovered_preexist)
      uncovered_dir = dirname(dirname(uncovered_preexist))
      return(uncovered_dir)
    }

     return(NULL)
  })
  names(prev_dir) = metadata$ID
  prev_dir = prev_dir[sapply(prev_dir, length)>0]

  if (length(prev_dir) > 0)  {
    msg = announce_prev_results(prev_dir)
    for (m in msg)
      logger::log_info(m, sep = "\n\n")
    
  }

  return(prev_dir)
 }

#' Format "already in comparative analysis" messages, grouped by origin directory
#'
#' Groups samples that share the exact same set of origin directories, then
#' builds one human-readable message per group (picking singular/plural
#' phrasing for both the sample count and the directory count), so that
#' e.g. several samples that all came from the same previous run are
#' reported together in a single message rather than one line each.
#'
#' @param prev_dir A named list (sample ID -> character vector of origin
#'   directories), as returned by [check_if_already_in_ca()].
#' @return A character vector of messages, one per distinct group of
#'   samples sharing the same origin directory set.
#' @noRd
announce_prev_results = function(prev_dir) {
  m_d = "Samples were already added to comparative analysis from direcotries:"
  m1_d = "Sample ID was already added to comparative analysis from direcotries:"
  m_d1 = "Samples were already added to comparative analysis from direcotry"
  m1_d1 = "Sample ID was already added to comparative analysis from direcotry"
  msg = character()
  while(length(prev_dir) >0) {
    pd = prev_dir[[1]]
    same = which(sapply(prev_dir, function(x) setequal(x, pd)))
    id = names(prev_dir[same])
    if (length(same) > 1) {
      id_string = paste(paste(id[seq_len(length(id)-1)], collapse = ", ")
                        , id[length(id)], sep = " and ")
    }
    pd_string = paste(pd, collapse = "\n")

    if (length(same) > 1 & length(pd) >1) {
      m = sub("Samples", paste("Samples", id_string), m_d)
      m = paste(m, pd_string, sep = "\n")
    }
    if (length(same) == 1 & length(pd) >1) {
      m = sub("ID", id, m1_d)
      m = paste(m, pd_string, sep = "\n")
    }
    if (length(same) > 1 & length(pd) == 1) {
      m = sub("Samples", paste("Samples", id_string), m_d1)
      m = paste(m, pd_string, sep = "\n")
    }
    if (length(same) == 1 & length(pd) == 1) {
      m = sub("ID", id, m1_d1)
      m = paste(m, pd_string, sep = "\n")
    }
    msg = c(msg, m)
    prev_dir = prev_dir[-same]
  }
  return(msg)
}


#' Apply the configured policy for samples already in comparative analysis
#'
#' Decides what to do with samples that [check_if_already_in_ca()] found
#' already have comparative-analysis files from a previous run, based on
#' `already_in_ca`: `"skip"` drops them from `metadata`, `"replace"` keeps
#' them (so this run's freshly-computed files overwrite the old ones),
#' `"ask_user"` asks which to keep (see [ask_user_already_ca()], over a
#' GUI popup or stdin), and `"quit"` aborts entirely. When `already_in_ca`
#' is `"ask_user"` but nobody actually answers, this falls back to
#' `"replace"` with a warning rather than aborting over a sample that has
#' simply been re-analyzed.
#'
#' @param metadata A data.frame with an `ID` column, the samples being
#'   added to comparative analysis.
#' @param prev_dir A named list (sample ID -> character vector of origin
#'   directories) of samples already found in comparative analysis, as
#'   returned by [check_if_already_in_ca()].
#' @param already_in_ca Policy string: one of `"skip"`, `"replace"`,
#'   `"ask_user"`, or `"quit"` (from `config$parameters$already_in_ca`).
#' @return `metadata`, filtered according to the chosen policy.
#' @noRd
already_in_ca_decide = function(metadata, prev_dir, already_in_ca) {

  # ask_user() can genuinely ask over stdin even when interactive() is
  # FALSE (e.g. `docker run -i`) - see ask_user.R - so this always tries
  # asking rather than assuming a non-interactive session means nobody's
  # there. If nobody actually answers within the timeout, falling back to
  # "replace" - the current run's freshly-computed results overwrite
  # whatever an earlier run added - rather than aborting over a sample
  # that's simply been re-analyzed.
  metadata = switch (already_in_ca,
                     "skip" = metadata[!metadata$ID %in% names(prev_dir), ],
                     "replace" = metadata,
                     "ask_user" = metadata[metadata$ID %in%
                                             tryCatch(
                                               ask_user_already_ca(ids = metadata$ID,
                                                                   prev_dir = prev_dir),
                                               tbprism_ask_user_no_answer = function(e) {
                                                 logger::log_warn(paste(c(
                                                   "already_in_ca is 'ask_user' but nobody",
                                                   "answered; replacing the previous",
                                                   "comparative-analysis results instead,",
                                                   "for:", names(prev_dir)), collapse = "\n"))
                                                 metadata$ID
                                               }), ],
                     "quit" = stop("Aborting: sample already in comparative analysis."),
                     stop("Invalid choice of policy for samples already added to comparative analysis")
  )
  return(metadata)
}

