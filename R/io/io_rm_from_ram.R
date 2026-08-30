#' Remove a previously RAM-staged file or directory from `/dev/shm`
#'
#' Companion cleanup to [io_copy_path_to_ram()]: looks up `basename(path)`
#' under `/dev/shm` and removes it, whether it's a directory or a plain
#' file. A no-op (with no warning) if nothing by that name exists there.
#'
#' @param path Path whose basename identifies the copy to remove from
#'   `/dev/shm` (only the basename is used, not the original directory).
#' @return `NULL`, invisibly. Called for its side effect of removing the
#'   RAM-staged copy.
#' @noRd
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
}