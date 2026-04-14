# Creating directory and subdirectories .
io_create_dirs = function(mother_dir, subdirs=NULL) {
  if (!dir.exists(mother_dir))
    dir.create(mother_dir)
  if (length(subdirs) >0) {
    for (subdir in subdirs) {
      if (!dir.exists(file.path(mother_dir, subdir)))
        dir.create(file.path(mother_dir, subdir))
      }
   }
}