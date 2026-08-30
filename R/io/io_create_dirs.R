# Creating directory and subdirectories .
#' Create a directory (and optional subdirectories under it), tolerating concurrent creation
#'
#' Creates `mother_dir` if it doesn't exist, then each path in `subdirs`
#' underneath it. Uses `recursive = TRUE` so a missing parent doesn't cause a
#' silent no-op, and re-checks `dir.exists()` after a failed `dir.create()`
#' call to tolerate the benign race where another concurrent pipeline run
#' creates the same shared directory first - while still erroring loudly on
#' a genuine failure (permissions, disk full, ...).
#'
#' @param mother_dir Path to the top-level directory to create.
#' @param subdirs Optional character vector of subdirectory paths (relative
#'   to `mother_dir`) to also create.
#' @return `NULL`, invisibly via the final expression; called for its
#'   side effect of creating directories.
#' @noRd
io_create_dirs = function(mother_dir, subdirs=NULL) {
  # recursive = TRUE so a missing parent doesn't cause a silent no-op; the
  # dir.exists() re-check after a failed dir.create() tolerates the benign
  # race where another concurrent process created the same directory first
  # (this pipeline is meant to have runs sharing directories), while still
  # catching a genuine failure (permissions, disk full, ...) loudly.
  if (!dir.exists(mother_dir)) {
    ok = dir.create(mother_dir, recursive = TRUE)
    if (!ok && !dir.exists(mother_dir))
      stop("Failed to create directory: ", mother_dir)
  }
  if (length(subdirs) >0) {
    for (subdir in subdirs) {
      d = file.path(mother_dir, subdir)
      if (!dir.exists(d)) {
        ok = dir.create(d, recursive = TRUE)
        if (!ok && !dir.exists(d))
          stop("Failed to create directory: ", d)
      }
    }
  }
}