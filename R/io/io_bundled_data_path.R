# The H37Rv reference genome and the WHO resistance-mutation catalogue
# (whotable/whovcf) are small (~11MB combined), static, and the same for
# every installation, so they ship inside the package itself
# (tbprism/inst/extdata/, canonical copies at reference_data/ in the repo
# root) rather than being something every user has to separately source
# and place under master_dir. TB_PRISM_REFERENCE_DATA lets that be
# overridden - e.g. to use a newer WHO catalogue edition, or a different
# reference build - without needing a new package version.

#' Resolve the path to a bundled reference-data file
#'
#' @param filename Name of the file under `tbprism/inst/extdata/` (or, if
#'   `TB_PRISM_REFERENCE_DATA` is set, under that directory instead).
#' @return The resolved absolute path. Does not check that the file exists.
#' @noRd
io_bundled_data_path = function(filename) {
  override = Sys.getenv("TB_PRISM_REFERENCE_DATA", unset = NA)
  if (!is.na(override)) return(file.path(override, filename))
  system.file("extdata", filename, package = "tbprism")
}
