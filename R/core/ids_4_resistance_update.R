ids_4_resistance_update = function(ids,
                             msg,
                             difflist,
                             update_policy) {

  if (length(difflist) ==0) return(ids)
  
  difflist_msg = sapply(names(difflist), function(id)
    gsub("\n", "\n ", paste0(id, ":\n", paste(difflist[[id]], collapse = "\n"))))

  logger::log_info(msg, "\n\n")
  for (x in difflist_msg) logger::log_info(x, "\n")

  ids = switch (update_policy,
          "skip" = setdiff(ids, names(difflist)),
          "replace" = ids,
          "quit" = quit("no"),
          "ask_user" = ask_user_update_resistance(ids,
                                                  msg,
                                                  difflist),
          stop("Invalid choice of resistance update policy")
          )
  return(ids)
}
