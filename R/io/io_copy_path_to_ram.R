io_copy_path_to_ram <- function(path) {
  
  if (ram_enough(path)) {
    logger::log_info(paste("Copying", path, "to /dev/shm"))
    x = system(paste("cp -r", shQuote(path),  "/dev/shm"))
    return(x ==0)
  } else return(FALSE)
  
}