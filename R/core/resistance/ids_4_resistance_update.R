#' Decide which sample IDs should have their resistance results updated
#'
#' Given the set of sample IDs whose new resistance results differ from what
#' is already on file (`names(difflist)`), decides which of `ids` should be
#' written into the shared results archive, according to `update_policy`:
#' `"skip"` drops the differing samples, `"replace"` keeps all of `ids`,
#' `"quit"` aborts the run via [stop()] (deliberately not `quit()`: that
#' would kill the R session outright and bypass the pipeline's normal
#' error-logging), and `"ask_user"` interactively asks per sample (see
#' `ask_user_update_resistance()`).
#'
#' @param ids All sample IDs from this run's batch.
#' @param msg Header message to log before the per-sample diffs.
#' @param difflist Named list (by sample ID) of difference descriptions from
#'   [compare_resistance_report()]; only samples with a non-empty entry are
#'   affected by `update_policy`.
#' @param update_policy One of `"skip"`, `"replace"`, `"quit"`, `"ask_user"`.
#' @return The subset of `ids` (or `ids` unchanged) that should be written
#'   into the shared results archive. Returns `ids` unchanged immediately if
#'   `difflist` is empty.
#' @noRd
ids_4_resistance_update = function(ids,
                             msg,
                             difflist,
                             update_policy) {

  if (length(difflist) ==0) return(ids)
  
  difflist_msg = sapply(names(difflist), function(id)
    gsub("\n", "\n ", paste0(id, ":\n", paste(difflist[[id]], collapse = "\n"))))

  logger::log_info(paste(msg, collapse = "\n"), "\n\n")
  for (x in difflist_msg) logger::log_info(x, "\n")

  ids = switch (update_policy,
          "skip" = setdiff(ids, names(difflist)),
          "replace" = ids,
          # Not quit("no"): that kills the R session outright, bypassing
          # log_abort()/run_step()'s error handling and logging entirely.
          # stop() gets caught and logged normally like any other failure.
          "quit" = stop("Aborting: resistance results differ from a previous run."),
          "ask_user" = ask_user_update_resistance(ids,
                                                  msg,
                                                  difflist),
          stop("Invalid choice of resistance update policy")
          )
  return(ids)
}
