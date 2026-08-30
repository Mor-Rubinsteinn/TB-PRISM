#' Filter a drug's mutation table down to the mutations worth reporting
#'
#' Which rows are kept is controlled by `what`: `"none"` keeps none,
#' `"status"` also keeps none (summary-only reports don't list individual
#' mutations), `"high"` keeps confidence grades 1-2 (`^(1|2)`), `"high_unkown"`
#' keeps grades 1-3, `"no_synonymous"` drops synonymous-effect rows, and
#' `"all"` keeps everything.
#'
#' @param resmut A drug's mutation table (with `Resistance confidence` and
#'   `Effect` columns), or a non-data.frame (returned unchanged - used for
#'   the `NULL`/no-mutations case).
#' @param what Which subset of mutations to keep; see above. Matched via
#'   [match.arg()].
#' @param fill If `TRUE` (default) and no rows are selected, return a
#'   single blank-filled row (so the report shows an empty line for this
#'   drug) instead of a genuinely empty (zero-row) table.
#' @return A filtered (and possibly blank-filled) mutation table, or
#'   `resmut` itself if it isn't a data.frame.
#' @noRd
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
      resmut = rbind(x, l)
      names(resmut) = names(x)
      return(resmut)
    }
    # return(resmut)
  }
  return(resmut[ind,])
}
