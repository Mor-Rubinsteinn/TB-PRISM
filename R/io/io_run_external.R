# Runs `cmd` with argument vector `args`, optionally inside a named conda
# environment via `conda run -n <env>`.
#
# `args` should be built as one vector element per flag/value (never a
# single pre-joined string with values spliced in via paste()/gsub()) -
# that avoids one value's content being mistaken for a different
# placeholder elsewhere in the command. Every element that comes from
# external data (a file path, sample ID, or other dynamic value) must still
# be wrapped in shQuote() by the caller before being added: system2() does
# NOT quote args itself (see ?system2, which documents that only `command`
# is auto-quoted) - it just joins them with spaces before handing the line
# to the shell, so an unquoted value containing a space would be silently
# split into two arguments.
io_run_external = function(cmd, args = character(), env = NULL,
                           stdout = TRUE, stderr = TRUE) {
  if (!is.null(env)) {
    full_cmd = "conda"
    full_args = c("run", "-n", shQuote(env), cmd, args)
  } else {
    full_cmd = cmd
    full_args = args
  }
  logger::log_info(paste(c(full_cmd, full_args), collapse = " "))
  out = system2(full_cmd, full_args, stdout = stdout, stderr = stderr)
  status = attr(out, "status")
  if (is.null(status)) status = 0
  list(status = status, output = out, cmd_str = paste(c(cmd, args), collapse = " "))
}
