git_version = function(gitdir) {
  if (dir.exists(gitdir)) {
    cmd = paste0("git --git-dir=", shQuote(paste0(gitdir, "/.git")), " log")
    x = tryCatch(system(cmd, intern = T),
                 error = function(e) NULL)
    if (length(x) >0) {
      x = x[1:(grep("^Date: ", x)[1])]
      x = gsub(" +<.*@.*>", "", x)
      x[length(x)] = gsub(" \\+[0-9]+$", "", x[length(x)])
      return(x)
    }
  }
  return(c("commit unknown", "Author: unknown", "Date: unknown"))
}

git_tag = function(gitdir) {
  cmd = paste0("git --git-dir=", shQuote(paste0(gitdir, "/.git")), " tag")
  tag = tryCatch(system(cmd, intern = T),
                 error = function(e) NULL)
  return(tag)
}

