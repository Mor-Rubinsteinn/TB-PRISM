#' Copy a directory or file into `/dev/shm` (RAM-backed tmpfs) if there's room
#'
#' Used to stage large, repeatedly-read inputs (e.g. the Kraken2 database) in
#' RAM for faster access. Checks the actual available space at `/dev/shm`
#' itself via [ram_enough()] first and skips the copy (returning `FALSE`)
#' rather than risking an out-of-space condition; also returns `FALSE` if
#' the underlying `cp` command fails.
#'
#' @param path Path to the file or directory to copy into `/dev/shm`.
#' @return `TRUE` if the copy succeeded, `FALSE` if it was skipped (not
#'   enough room at `/dev/shm`) or failed.
#' @noRd
io_copy_path_to_ram <- function(path) {
  shm_dir = "/dev/shm"

  if (!ram_enough(path, destination = shm_dir)) {
    logger::log_warn(paste("Not enough room at", shm_dir, "to copy", path, "- skipping"))
    return(FALSE)
  }

  logger::log_info(paste("Copying", path, "to", shm_dir))
  x = system(paste("cp -r", shQuote(path), shQuote(shm_dir)))
  if (x != 0)
    logger::log_warn(paste("Failed to copy", path, "to", shm_dir, "(cp exited", x, ")"))
  return(x == 0)
}
