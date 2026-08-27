# Creating directory and subdirectories .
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