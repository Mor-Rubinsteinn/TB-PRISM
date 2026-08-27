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
                           stdout = TRUE, stderr = TRUE, timeout = 0) {
  if (!is.null(env)) {
    # Bare "conda" relies on it being on PATH, which system2() does not
    # necessarily inherit the same way an interactive shell does (notably:
    # RStudio Server sessions often don't source the shell startup files
    # that "conda init" adds PATH to). TB_PRISM_CONDA_BIN lets that be
    # overridden with an absolute path, mirroring TB_PRISM_MASTER_DIR/
    # TB_PRISM_KRAKEN_DB in load_config(); every conda invocation in the
    # pipeline funnels through here, so fixing it in this one place covers
    # all of them.
    full_cmd = Sys.getenv("TB_PRISM_CONDA_BIN", unset = "conda")
    full_args = c("run", "-n", shQuote(env), cmd, args)
  } else {
    full_cmd = cmd
    full_args = args
  }
  logger::log_info(paste(c(full_cmd, full_args), collapse = " "))
  # timeout defaults to 0 (no timeout, R's own default) since a universally
  # correct value doesn't exist across the very different tools this
  # funnels through (fastqc/multiqc run in seconds, MTBseq/kraken2 can
  # legitimately run for hours) - callers that want a watchdog for a
  # specific command can pass one explicitly. On timeout, system2() kills
  # the process and sets a non-zero status (124), so it's picked up below
  # exactly like any other command failure.
  out = system2(full_cmd, full_args, stdout = stdout, stderr = stderr, timeout = timeout)
  status = attr(out, "status")
  if (is.null(status)) status = 0
  list(status = status, output = out, cmd_str = paste(c(cmd, args), collapse = " "))
}
