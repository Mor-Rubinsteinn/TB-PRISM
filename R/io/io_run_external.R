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
#' Run an external command via [system2()], optionally inside a named conda environment
#'
#' The single funnel every external-tool invocation in the pipeline
#' (fastqc, multiqc, kraken2, MTBseq, snakemake, Trimmomatic, ...) goes
#' through, so fixes here (conda-binary resolution, logging, timeout
#' handling) apply everywhere at once.
#'
#' If `env` is given, the command actually run is
#' `<conda bin> run -n <env> <cmd> <args...>`. The conda binary itself is
#' resolved from the `TB_PRISM_CONDA_BIN` environment variable (falling back
#' to bare `"conda"`, which relies on it being on `PATH`) because
#' [system2()] does not necessarily inherit `PATH` the way an interactive
#' shell does - notably, RStudio Server sessions often don't source the
#' shell startup files that `conda init` adds `PATH` to.
#'
#' `args` should be built by the caller as one vector element per flag/value
#' (never a single pre-joined string with values spliced in via
#' `paste()`/`gsub()`), and every element that comes from external data (a
#' file path, sample ID, or other dynamic value) must already be wrapped in
#' [shQuote()] by the caller: [system2()] does not quote `args` itself (see
#' `?system2`, which documents that only `command` is auto-quoted) - it just
#' joins them with spaces before handing the line to the shell, so an
#' unquoted value containing a space would be silently split into two
#' arguments.
#'
#' `timeout` defaults to `0` (no timeout) since a universally correct value
#' doesn't exist across the very different tools this funnels through
#' (fastqc/multiqc run in seconds, MTBseq/kraken2 can legitimately run for
#' hours); callers that want a watchdog for a specific command can pass one
#' explicitly. On timeout, [system2()] kills the process and sets a
#' non-zero status (124), which is reported like any other command failure.
#'
#' @param cmd Name (or path) of the external command to run.
#' @param args Character vector of command-line arguments, one element per
#'   flag/value (see quoting notes above).
#' @param env Optional name of a conda environment to run `cmd` inside via
#'   `conda run -n <env>`; if `NULL` (default), `cmd` is run directly.
#' @param stdout Passed through to [system2()]; controls how the command's
#'   standard output is captured/displayed (default `TRUE`).
#' @param stderr Passed through to [system2()]; controls how the command's
#'   standard error is captured/displayed (default `TRUE`).
#' @param timeout Passed through to [system2()]'s `timeout` argument, in
#'   seconds; `0` (default) means no timeout.
#' @return A list with `status` (the command's exit status, `0` on
#'   success), `output` (captured stdout/stderr, per `stdout`/`stderr`), and
#'   `cmd_str` (the command and args, joined into one string, for logging/
#'   error messages - excludes the conda wrapper even when `env` is set).
#' @noRd
io_run_external = function(cmd, args = character(), env = NULL,
                           stdout = TRUE, stderr = TRUE, timeout = 0, 
                           verbose = TRUE) {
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
  if (verbose) 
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
