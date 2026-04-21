git_version = function(gitdir) {
  cmd = paste("git --git-dir=", gitdir, "/.git log", sep ="")
  x = system(cmd, intern = T)
  x = x[1:(grep("^Date: ", x)[1])]
  x = gsub(" +<.*@.*>", "", x)
  x[length(x)] = gsub(" \\+[0-9]+$", "", x[length(x)])
  return(x)
}

git_tag = function(gitdir) {
  cmd = paste("git --git-dir=", gitdir, "/.git tag", sep ="")
  x = system(cmd, intern = T)
  return(x)
}

