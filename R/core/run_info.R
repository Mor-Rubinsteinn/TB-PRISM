run_info = function(pipeline_dir, session = FALSE) {
  msg = paste(basename(pipeline_dir), git_tag(pipeline_dir))
  msg = c(msg, git_version(pipeline_dir))
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  msg = c(msg, timestamp)
  if (session) {
    sinfo = sessione_info()
    msg = paste(c(msg, sinfo, ""), collapse = "\n")
  }
  return(msg)
}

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

session_info = function() {
  si = capture.output(sessionInfo())
  si = gsub("^ +", "", si)
  si = gsub("^\\[[0-9]+\\]", "", si)
  si = gsub("^ *", "", si)
  si = gsub(" +$", "", si)
}
