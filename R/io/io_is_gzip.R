#' Check whether a file is gzip-compressed by inspecting its magic bytes
#'
#' Reads the first two bytes of `file_path` and compares them against the
#' gzip magic number (`0x1f 0x8b`), rather than relying on the file
#' extension, so a mis-named or extension-less file is still detected
#' correctly.
#'
#' @param file_path Path to the file to check.
#' @return `TRUE` if the file starts with the gzip magic bytes, `FALSE` if
#'   it doesn't or if `file_path` doesn't exist.
#' @noRd
io_is_gzip = function(file_path){
  if (!file.exists(file_path)) return(FALSE)
# Read the first two bytes
  con <- file(file_path, "rb")
  magic <- readBin(con, what = "raw", n = 2)
  close(con)
  # Check if they match 1f 8b
  identical(magic, as.raw(c(0x1f, 0x8b)))
}

#' Gzip-compress a file in place via the external `gzip` command
#'
#' Shells out to `gzip <file_path>`, which replaces the original file with
#' `<file_path>.gz`. Errors (via `stop()`) if the `gzip` command exits with
#' a non-zero status.
#'
#' @param file_path Path to the file to compress.
#' @return The path of the resulting `.gz` file (`file_path` with `.gz`
#'   appended).
#' @noRd
io_gzip_file =function(file_path) {
  x = tryCatch(system(paste("gzip", shQuote(file_path))))
  if (x != 0)
    stop("command failed: gzip ", file_path)
  return(paste0(file_path, ".gz"))
}