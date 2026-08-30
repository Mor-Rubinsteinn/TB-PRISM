#' Thin wrapper around [write()] for writing lines of text to a file
#'
#' @param text Character vector to write, one element per line.
#' @param filename Path to write to (overwritten if it exists).
#' @return `NULL`, invisibly (the return value of [write()]).
#' @noRd
io_write = function(text, filename) {
  write(text, file = filename)
}
