#' Filter samples by coverage depth before adding them to comparative analysis
#'
#' Identifies samples below `min_cover` (via [check_covarege_depth()]) and
#' decides whether to keep them anyway, per `include_policy`: `"skip"`
#' drops them, `"takeall"` keeps everyone, `"quit"` aborts, `"ask_user"`
#' prompts (over a GUI popup or stdin, see `ask_user()`), falling back to
#' `"skip"` automatically, with a warning, if nobody actually answers.
#'
#' @param metadata Sample metadata with `ID` column.
#' @param statistics MTBseq general statistics table, passed through to
#'   [check_covarege_depth()].
#' @param min_cover Minimum acceptable median coverage depth.
#' @param include_policy One of `"skip"`, `"takeall"`, `"quit"`,
#'   `"ask_user"`.
#' @return `metadata` filtered down to the samples to include.
#' @noRd
filter_by_cover = function(metadata,
                           statistics,
                           min_cover,
                           include_policy) {
  
  # Finding which samples have median cover below the cutoff
  x = check_covarege_depth(metadata = metadata, 
                           statistics = statistics, 
                           min_cover = min_cover)
  if (any(!x$good)) {
    msg = paste(x$failed[!x$good], collapse = "\n")
    logger::log_info(msg)
    # ask_user() can genuinely ask over stdin even when interactive() is
    # FALSE (e.g. `docker run -i`) - see ask_user.R - so this always tries
    # asking rather than assuming a non-interactive session means nobody's
    # there. If nobody actually answers within the timeout, falling back to
    # "skip" - the same as if that had been configured - rather than
    # aborting the whole run over samples that only failed a coverage
    # cutoff.
    samples2take = switch(include_policy,
                          skip = metadata$ID[x$good],
                          takeall = metadata$ID,
                          quit = quit(),
                          ask_user = tryCatch(
                            ask_user_add_to_ca(ids = metadata$ID,
                                               failed = x$failed),
                            tbprism_ask_user_no_answer = function(e) {
                              logger::log_warn(paste(c(
                                "comparative_analysis_include_policy is",
                                "'ask_user' but nobody answered; skipping the",
                                "samples with low coverage instead:",
                                metadata$ID[!x$good]), collapse = "\n"))
                              metadata$ID[x$good]
                            }))
    metadata = metadata[metadata$ID %in% samples2take, ]
  }
  return(metadata)
}
