io_is_gzip = function(file_path){
  if (!file.exists(file_path)) return(FALSE)
# Read the first two bytes
  con <- file(file_path, "rb")
  magic <- readBin(con, what = "raw", n = 2)
  close(con)
  # Check if they match 1f 8b
  identical(magic, as.raw(c(0x1f, 0x8b)))
}

io_gzip_file =function(file_path) {
  x = tryCatch(system(paste("gzip", shQuote(file_path))))
  if (x != 0)
    stop("command failed: gzip ", file_path)
  return(paste0(file_path, ".gz"))
}