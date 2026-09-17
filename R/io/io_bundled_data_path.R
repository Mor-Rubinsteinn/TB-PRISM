# The H37Rv reference genome is small (~4.4MB), static, and the same for
# every installation, so it ships inside the package itself
# (tbprism/inst/extdata/, canonical copy at reference_data/ in the repo
# root) rather than being something every user has to separately source
# and place under master_dir. TB_PRISM_REFERENCE_DATA lets that be
# overridden - e.g. to use a different reference build - without needing a
# new package version. (The WHO resistance-mutation catalogue and the
# per-draft-level reference genomes are bundled similarly, but under
# dependencies/resistance_catalog/ and dependencies/draft_genomes/ - read
# directly via pipeline_dir, not through this function.)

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
