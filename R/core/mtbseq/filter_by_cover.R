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
