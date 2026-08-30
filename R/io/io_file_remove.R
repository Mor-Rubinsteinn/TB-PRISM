#' Thin wrapper around [file.remove()]
#'
#' @param files Character vector of file paths to remove.
#' @return Logical vector, one element per path in `files`, indicating
#'   whether removal succeeded (see [file.remove()]).
#' @noRd
io_file_remove = function(files)
  file.remove(files)