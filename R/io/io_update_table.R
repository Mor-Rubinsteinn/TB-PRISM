io_update_table = function(df, filename) {
  write.table(x = df, file =filename, append = F, quote = F, sep = "\t", 
              row.names = F)
  curr_date = format(Sys.Date(), "%Y-%m-%d_%Z")
  newfilename <- paste0(
    tools::file_path_sans_ext(filename),
    "_", curr_date,
    ".", tools::file_ext(filename)
  )
  if (file.exists(newfilename)) {
    curr_time = format(Sys.time(), "%Y-%m-%d_%H-%M-%S_%Z")
    newfilename = sub(curr_date, curr_time, newfilename)
  }
  write.table(x = df, file =newfilename, append = F, quote = F, sep = "\t", 
              row.names = F)
}
