#' Check whether a file name matches any of a set of patterns
#'
#' @param myfile A file path or name to check; returns `TRUE` immediately
#'   if empty (nothing to reject).
#' @param patterns A list/vector of regex patterns to try against
#'   `basename(myfile)`.
#' @return `TRUE` if `myfile`'s basename matches any pattern in `patterns`
#'   (or `myfile` is empty), `FALSE` otherwise.
#' @noRd
check_file_type = function(myfile, patterns) {
  if (length(myfile) == 0) return(TRUE)
  myfile = basename(myfile)
  for (pattern in patterns) {
    m <- regexec(pattern, myfile)
    res <- regmatches(myfile, m)[[1]]
    if (length(res) > 0)
      return(TRUE)
  }
  return(FALSE)
}

