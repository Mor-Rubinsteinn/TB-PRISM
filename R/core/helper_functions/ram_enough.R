# Checking if there is enough available memory to copy the content of 'path' into it 

ram_enough = function(path, safe_margin = 1.01) {
  x = system("free", intern = T)
  x = strsplit(x, split = " +")
  ram = x[[2]][x[[1]] == "free"]
  ram = as.numeric(ram)
  x = system(paste("du", shQuote(path)), intern = T)
  if (length(grep("^[0-9]+( |\t)", x)) ==0) dbsize = 0 else
    dbsize = as.numeric(gsub("( |\t).*", "",x))
  dbsize = sum(dbsize)
  logger::log_info("The size of {path}: {dbsize}")
  logger::log_info("Free memory: {ram}")
  return(ram > dbsize * safe_margin)
}