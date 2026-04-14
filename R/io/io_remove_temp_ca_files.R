io_remove_temp_ca_files = function(draftdir, stamp) {
  dirs = list.dirs(draftdir)
  l = io_list_input_files(dirs, patterns = paste0("^", stamp))
  file.remove(l)
}
                                   
