#' Check whether there's enough available RAM to hold a directory's contents
#'
#' Reads `MemAvailable` directly from `/proc/meminfo` (rather than parsing
#' the text output of `free`, whose column layout - and units, historically
#' a source of an off-by-1024 bug here - isn't guaranteed to stay stable
#' across locales/versions; `/proc/meminfo` values are always reported in
#' kB), and compares it against the total size of `path` (e.g. before
#' copying a Kraken2 database into a RAM-backed location).
#'
#' @param path Path to a directory whose total size should fit in memory.
#' @param safe_margin Multiplier applied to `path`'s size before comparing
#'   to available memory, to require some headroom rather than an exact
#'   fit.
#' @return `TRUE` if available memory exceeds `path`'s size times
#'   `safe_margin`; `FALSE` otherwise, including if `MemAvailable` couldn't
#'   be read (logged as a warning, erring on the side of "not enough RAM").
#' @noRd
ram_enough = function(path, safe_margin = 1.01) {
  # Reading MemAvailable directly from /proc/meminfo instead of parsing the
  # text output of `free`, whose column layout (and units, historically a
  # source of an off-by-1024 bug here) is not guaranteed to stay stable
  # across locales/versions. /proc/meminfo values are always reported in kB.
  meminfo = readLines("/proc/meminfo")
  line = grep("^MemAvailable:", meminfo, value = TRUE)
  if (length(line) == 0) {
    logger::log_warn("Could not read MemAvailable from /proc/meminfo; assuming not enough RAM.")
    return(FALSE)
  }
  ram_kb = as.numeric(regmatches(line, regexpr("[0-9]+", line)))
  ram = ram_kb * 1024
  dbsize = sum(fs::dir_info(path)$size)
  logger::log_info("The size of {path}: {dbsize} bytes")
  logger::log_info("Free memory: {ram} bytes")
  return(ram > dbsize * safe_margin)
}