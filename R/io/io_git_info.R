#' Get the latest git commit/author/date line from a repository, for provenance reporting
#'
#' Runs `git log` against `gitdir` and extracts the commit, author, and date
#' lines from the first (most recent) log entry, stripping the author's
#' email address and the date's UTC offset. Used to stamp reports with which
#' TB-PRISM version produced them. Falls back to `"commit unknown"` /
#' `"Author: unknown"` / `"Date: unknown"` if `gitdir` isn't a directory, the
#' `git log` command fails, or its output doesn't have the expected shape
#' (e.g. no line starting with `"Date: "`, which could happen with an
#' unusual git log format/locale/pretty-format) - the whole parse is wrapped
#' in one `tryCatch` so any of those failure modes degrades gracefully
#' instead of raising an error.
#'
#' @param gitdir Path to the repository's working directory (its `.git`
#'   subdirectory is used as `--git-dir`).
#' @return Character vector of the commit/author/date lines from the latest
#'   git log entry, or the fallback vector described above on failure.
#' @noRd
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

#' Get the list of git tags in a repository
#'
#' @param gitdir Path to the repository's working directory (its `.git`
#'   subdirectory is used as `--git-dir`).
#' @return Character vector of tag names, or `NULL` if the `git tag` command
#'   fails.
#' @noRd
git_tag = function(gitdir) {
  cmd = paste0("git --git-dir=", shQuote(paste0(gitdir, "/.git")), " tag")
  tag = tryCatch(system(cmd, intern = T),
                 error = function(e) NULL)
  return(tag)
}

