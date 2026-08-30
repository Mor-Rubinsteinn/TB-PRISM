#' Filter samples by coverage depth before adding them to comparative analysis
#'
#' Identifies samples below `min_cover` (via [check_covarege_depth()]) and
#' decides whether to keep them anyway, per `include_policy`: `"skip"`
#' drops them, `"takeall"` keeps everyone, `"quit"` aborts, `"ask_user"`
#' prompts interactively (falling back to `"skip"` automatically, with a
#' warning, if the session isn't interactive - there's no one to answer a
#' prompt in a batch/HPC run).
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
    # A human isn't there to answer in a non-interactive (batch/HPC)
    # session, so falling back to "skip" - the same as if that had been
    # configured - rather than aborting the whole run over samples that
    # only failed a coverage cutoff.
    if (include_policy == "ask_user" && !interactive()) {
      logger::log_warn(paste(c(
        "comparative_analysis_include_policy is 'ask_user' but this session",
        "is not interactive; skipping the samples with low coverage instead",
        "of asking:", metadata$ID[!x$good]), collapse = "\n"))
      include_policy = "skip"
    }
    samples2take = switch(include_policy,
                          skip = metadata$ID[x$good],
                          takeall = metadata$ID,
                          quit = quit(),
                          ask_user = ask_user_add_to_ca(ids = metadata$ID,
                                                        failed = x$failed))
    metadata = metadata[metadata$ID %in% samples2take, ]
  }
  return(metadata)
}
