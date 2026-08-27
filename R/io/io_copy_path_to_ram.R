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
