update_resistance = function(ids,
                             resistance,
                             msg,
                             update_policy) {
  
  for (x in msg) logger::log_info(x, "\n")
  
  if (update_policy == "ask_user")
    update_policy = ui_update_ask_user(msg)
    
  resistance = switch (update_policy, 
                       "skip" = NULL, 
                       "replace" = resistance, 
                       "quit" = quit("no"),
                       stop("Invalid choice of kraken update policy")
  )
  return(resistance)
}


update_resistance_mutations = function(resistance,
                             msg,
                             update_policy) {
  
  for (x in msg) logger::log_info(x, "\n")
  
  if (update_policy == "ask_user")
    update_policy = ui_update_ask_user(msg)
  
  resistance = switch (update_policy, 
                       "skip" = NULL, 
                       "replace" = resistance, 
                       "quit" = quit("no"),
                       stop("Invalid choice of kraken update policy")
  )
  return(resistance)
}
