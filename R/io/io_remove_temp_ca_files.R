io_remove_temp_ca_files = function(draftdir, stamp) {
  dirs = list.dirs(draftdir)
  dirs = dirs[basename(dirs) != "Groups"]
  l = io_list_input_files(dirs, patterns = paste0("^", stamp), 
                          step_name = "Find clusters")
  file.remove(l)
}

