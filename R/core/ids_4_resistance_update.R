ids_4_resistance_update = function(ids,
                             msg,
                             difflist,
                             update_policy) {

  if (length(difflist) ==0) return(ids)

  for (x in msg) logger::log_info(x, "\n")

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
