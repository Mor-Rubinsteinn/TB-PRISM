git_version = function(gitdir) {
  fallback = c("commit unknown", "Author: unknown", "Date: unknown")
  if (!dir.exists(gitdir)) return(fallback)

  cmd = paste0("git --git-dir=", shQuote(paste0(gitdir, "/.git")), " log")
  # Wrapping the whole parse, not just the system() call, in one tryCatch:
  # an unusual git log format/locale/pretty-format (no line starting with
  # "Date: ") would otherwise throw a low-level "NA/NaN argument" error
  # from 1:NA below instead of falling back gracefully like every other
  # failure mode here already does.
  tryCatch({
    x = system(cmd, intern = T)
    if (length(x) == 0) stop("empty git log output")
    date_line = grep("^Date: ", x)[1]
    if (is.na(date_line)) stop("no 'Date: ' line found in git log output")
    x = x[1:date_line]
    x = gsub(" +<.*@.*>", "", x)
    x[length(x)] = gsub(" \\+[0-9]+$", "", x[length(x)])
    x
  }, error = function(e) fallback)
}

git_tag = function(gitdir) {
  cmd = paste0("git --git-dir=", shQuote(paste0(gitdir, "/.git")), " tag")
  tag = tryCatch(system(cmd, intern = T),
                 error = function(e) NULL)
  return(tag)
}

