reportmut = function(resmut, 
                     what = c("none", "status", "high",  
                                     "high_unkown", "no_synonymous", "all"), 
                     fill = TRUE) {
  what <- match.arg(what)
  if (!is.data.frame(resmut)) return(resmut)
  if (nrow(resmut) ==0) {
    ind = 0
  } else {
    ind = switch(EXPR = what, 
                 "none" = -1, 
                 "status" = 0, 
                 "high" = grep("^(1|2)", resmut$`Resistance confidence`),
                 "high_unkown" = grep("^(1|2|3)", resmut$`Resistance confidence`),
                 "no_synonymous" = grep("synonymous", resmut$Effect, invert = T),
                 "all" = 1:nrow(resmut))
  }
  if (sum(ind) < 1) {
    x = resmut[0, ]
    if (fill) {
      l = lapply(x, function(x) "")
      resmut = rbind(resmut, l)
      names(resmut) = names(x)
      return(resmut)
    }
    return(resmut)
  }
  return(resmut[ind,])
}
