run_info = function(pipeline_dir, 
                    session = FALSE, 
                    runtime = FALSE) {
  
  info = paste(basename(pipeline_dir), git_tag(pipeline_dir))
  info = c(info, git_version(pipeline_dir))
  if (runtime) 
    info = c(info, format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  if (session) {
    sinfo = session_info()
    info = paste(c(info, sinfo, ""), collapse = "\n")
  }
  return(info)
}

session_info = function() {
  si = capture.output(sessionInfo())
  si = gsub("^ +", "", si)
  si = gsub("^\\[[0-9]+\\]", "", si)
  si = gsub("^ *", "", si)
  si = gsub(" +$", "", si)
  return(si)
}
