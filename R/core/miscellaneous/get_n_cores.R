#' Resolve the configured core-count mode to an actual number of cores
#'
#' @param mode Core-count setting: `"default"` (let the underlying tool
#'   pick), `"available"` (use `nproc`'s count), or a string/number giving
#'   an explicit core count. Returns `NULL` immediately if empty.
#' @return `NULL` for `mode = "default"` (or an empty `mode`), the output
#'   of `nproc` as a number for `"available"`, or the parsed integer
#'   otherwise. Errors if `mode` is none of these and doesn't parse as an
#'   integer.
#' @noRd
get_n_cores = function(mode) {
  if (length(mode) == 0) return(NULL)
  mode = as.character(mode)
  n_cores = switch (mode,
          "default" = NULL,
          "available" = as.numeric(system("nproc", intern = T)),
          {
            n = suppressWarnings(as.integer(mode))
            if (is.na(n))
              stop("Invalid value for number of cores (nc): ", mode)
            n
          }
          )
  return(n_cores)
}
  