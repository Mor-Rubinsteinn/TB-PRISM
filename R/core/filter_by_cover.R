filter_by_cover = function(metadata,
                           statistics,
                           min_cover, 
                           include_policy) {
  
  # Finding which samples have median cover below the cutoff
  x = check_covarege_depth(metadata = metadata, 
                           statistics = statistics, 
                           min_cover = min_cover)
  if (any(!x$good)) {
    failed = x$failed
    msg = paste((failed[!x$good], sep = "\n"))
    logger::log_info(msg)
    samples2take = switch(include_policy,
                          skip = metadata$ID[x$good],
                          takeall = metadata$ID,
                          quit = quit(),
                          ask_user = ask_user_add_to_ca(ids, failed))
    metadata = metadata[metadata$ID %in% samples2take, ]
  }
  return(metadata)
}
