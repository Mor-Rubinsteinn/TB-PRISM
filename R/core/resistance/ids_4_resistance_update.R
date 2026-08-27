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
