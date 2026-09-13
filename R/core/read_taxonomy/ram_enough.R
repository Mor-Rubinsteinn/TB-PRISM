#' Check whether there's enough room at a RAM-backed destination to hold a
#' directory's contents
#'
#' Checks the actual available space *of `destination` itself* (via `df`,
#' rather than parsing its human-readable text output whose column layout
#' - and units, historically a source of an off-by-1024 bug here - isn't
#' guaranteed to stay stable across locales/versions; `--output=avail -B1`
#' asks `df` itself for a single, byte-denominated column instead), and
#' compares it against the total size of `path` (e.g. before copying a
#' Kraken2 database into a RAM-backed location).
#'
#' This deliberately does NOT check overall system memory (e.g.
#' `/proc/meminfo`'s `MemAvailable`, what an earlier version of this
#' function checked): `/dev/shm` is capped by its own tmpfs size limit,
#' which is independent of total system RAM and can be far smaller -
#' notably, Docker defaults `/dev/shm` to 64MB regardless of how much RAM
#' the host actually has free, and even an explicit `--shm-size` is
#' commonly still far smaller than total RAM. Confirmed directly: a real
#' run reported 338GB of system memory free (correctly) via the old check,
#' immediately followed by `cp: No space left on device` copying an 83GB
#' database into a container with `--shm-size=4g` - the two numbers
#' answer different questions, and only the destination's own free space
#' answers the one that actually determines whether the copy will
#' succeed.
#'
#' @param path Path to a directory whose total size should fit in
#'   `destination`.
#' @param destination Path to the RAM-backed destination `path` would be
#'   copied into (default `/dev/shm`, [io_copy_path_to_ram()]'s own
#'   hardcoded destination - passed explicitly here rather than assumed
#'   twice, so the two can't drift apart).
#' @param safe_margin Multiplier applied to `path`'s size before comparing
#'   to available space, to require some headroom rather than an exact
#'   fit.
#' @return `TRUE` if `destination`'s available space exceeds `path`'s size
#'   times `safe_margin`; `FALSE` otherwise, including if that available
#'   space couldn't be determined (logged as a warning, erring on the side
#'   of "not enough room").
#' @noRd
ram_enough = function(path, destination = "/dev/shm", safe_margin = 1.01) {
  avail_out = suppressWarnings(system2("df", c("--output=avail", "-B1", shQuote(destination)),
                                       stdout = TRUE, stderr = TRUE))
  avail_line = grep("^[0-9]+$", trimws(avail_out), value = TRUE)
  if (length(avail_line) == 0) {
    logger::log_warn(paste0("Could not determine available space at ", destination,
                            " via df; assuming not enough room."))
    return(FALSE)
  }
  avail = as.numeric(avail_line[1])
  dbsize = sum(fs::dir_info(path)$size)
  logger::log_info("The size of {path}: {dbsize} bytes")
  logger::log_info("Available space at {destination}: {avail} bytes")
  return(avail > dbsize * safe_margin)
}