io_rm_from_ram <- function(path) {
  path = basename(path)
  if (dir.exists(file.path("/dev/shm", path))) {
    logger::log_info(paste("Removing", path, "from /dev/shm/"))
    unlink(file.path("/dev/shm", path), recursive = T)
  }
  if (file.exists(file.path("/dev/shm", path))) {
    logger::log_info(paste("Removing", path, "from /dev/shm/"))
    file.remove(file.path("/dev/shm", path))
  }
  # if (file.exists(file.path("/dev/shm", path))) {
  #   log_info(paste("Removing", path, "from /dev/shm/"))
  #   x = system(paste("rm -rf", file.path("/dev/shm", path)))
  #   return(x ==0)
  # }
  
}