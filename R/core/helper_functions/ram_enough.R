# Checking if there is enough available memory to copy the content of 'path' into it 

ram_enough = function(path, safe_margin = 1.01) {
  x = system("free", intern = T)
  x = strsplit(x, split = " +")
  ram = x[[2]][x[[1]] == "available"]
  ram = as.numeric(ram)
  dbsize = sum(fs::dir_info(path)$size)
  logger::log_info("The size of {path}: {dbsize}")
  logger::log_info("Free memory: {ram}")
  return(ram > dbsize * safe_margin)
}