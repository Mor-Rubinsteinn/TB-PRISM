
delete_by_read_file = function(myfile){
  if (!file.exists(myfile)) return(NULL)
  logger::log_info("Delete file with per-read assignment {myfile}")
  file.remove(myfile) # Delete file with per-read assignment
}
