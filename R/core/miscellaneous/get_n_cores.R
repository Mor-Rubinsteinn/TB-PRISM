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
  