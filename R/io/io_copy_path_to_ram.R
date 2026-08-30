#' Copy a directory or file into `/dev/shm` (RAM-backed tmpfs) if there's room
#'
#' Used to stage large, repeatedly-read inputs (e.g. the Kraken2 database) in
#' RAM for faster access. Checks available RAM via [ram_enough()] first and
#' skips the copy (returning `FALSE`) rather than risking an out-of-memory
#' condition; also returns `FALSE` if the underlying `cp` command fails.
#'
#' @param path Path to the file or directory to copy into `/dev/shm`.
#' @return `TRUE` if the copy succeeded, `FALSE` if it was skipped (not
#'   enough RAM) or failed.
#' @noRd
io_copy_path_to_ram <- function(path) {

  if (!ram_enough(path)) {
    logger::log_warn(paste("Not enough RAM to copy", path, "to /dev/shm - skipping"))
    return(FALSE)
  }

  logger::log_info(paste("Copying", path, "to /dev/shm"))
  x = system(paste("cp -r", shQuote(path),  "/dev/shm"))
  if (x != 0)
    logger::log_warn(paste("Failed to copy", path, "to /dev/shm (cp exited", x, ")"))
  return(x == 0)
}
