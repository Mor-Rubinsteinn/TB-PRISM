filter_by_cover = function(metadata,
                           statistics,
                           min_cover,
                           include_policy) {
  
  # Finding which samples have median cover below the cutoff
  x = check_covarege_depth(metadata = metadata, 
                           statistics = statistics, 
                           min_cover = min_cover)
  if (any(!x$good)) {
    failed = x$failed[!x$good]
    cat(failed, sep = "\n")
    failed = paste0(failed, ", Do you stil want to include it in the list of ", 
                    "samples for comparative analysis?")
    samples2take = switch(include_policy,
                          skip = metadata$ID[x$good],
                          takeall = metadata$ID,
                          quit = quit(),
                          ask_user_all = ask_user_all(failed),
                          ask_user_onebyone = ask_user_onebyone(failed))
    metadata = metadata[metadata$ID %in% samples2take, ]
  }
  return(metadata)
}
