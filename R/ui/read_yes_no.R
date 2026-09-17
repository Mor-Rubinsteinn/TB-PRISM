# readline() doesn't actually read stdin under Rscript at all - confirmed
# directly: it returns "" immediately regardless of what's available
# there (even real, already-piped-in content never gets consumed), since
# it depends on interactive() being TRUE, which Rscript never reports -
# and can't be made to, short of forcing R's whole top-level loop into
# interactive mode via --interactive, which then stops a script argument
# (-e/-f) from running at all (confirmed directly: R --interactive -f
# script.R never executed script.R - it started reading top-level
# commands from stdin instead, exactly as R's own documentation describes
# --interactive doing).
#
# readLines(con = "stdin", n = 1) reads stdin correctly regardless of
# interactive() (e.g. `docker run -i` keeps stdin connected to wherever
# the container's own stdin came from, letting an operator type a real
# answer) - but blocks indefinitely if stdin is left open with nobody
# ever writing to it (e.g. `docker run -i` used in an unattended script,
# with no live human actually watching), and R has no reliable way to
# bound that from the R side: setTimeLimit() cannot interrupt a blocking
# read() system call (confirmed directly - it just hangs past the limit
# regardless), and isIncomplete()/isOpen() on a non-blocking connection
# don't reliably distinguish "stdin is closed" from "stdin is open but
# idle" either (confirmed directly against a real, held-open pipe - both
# report the same way). Bash's own `read -t` builtin gets this right,
# because it's built directly on select()/poll() timeout semantics: it
# returns immediately (not waiting out the timeout) both when a line
# arrives and when stdin is already at EOF, and only actually waits up to
# the timeout when stdin is genuinely open but idle - confirmed directly
# across all three cases (closed stdin, real content, idle-open stdin),
# including that the idle case is bounded at the timeout instead of
# hanging. So the actual read happens in a small bash subprocess instead
# of via R's own connection layer.

#' Read one line from stdin, working correctly under `Rscript`, bounded by a timeout
#'
#' @param prompt Prompt text to print before reading (no trailing newline
#'   added automatically).
#' @param timeout_sec Maximum seconds to wait for an answer if stdin is
#'   open but nobody has typed anything yet (default 300, matching this
#'   codebase's other user-facing wait, [io_acquire_lock()]'s lock
#'   timeout) - has no effect when stdin is already closed/at EOF, which
#'   is detected immediately regardless.
#' @return The line read (possibly `""`, if the answer was blank), or
#'   `NA_character_` if nobody answered within `timeout_sec` - meaning
#'   nobody was there to answer, not that they answered with nothing.
#' @noRd
read_stdin_line = function(prompt, timeout_sec = 300) {
  cat(prompt)
  script = paste0("if read -t ", timeout_sec,
                  " -r __line; then printf 'OK:%s' \"$__line\"; else printf 'FAIL'; fi")
  out = system2("bash", c("-c", shQuote(script)), stdout = TRUE, stderr = FALSE)
  out = paste(out, collapse = "\n")
  if (!startsWith(out, "OK:")) return(NA_character_)
  substring(out, 4)
}

#' Read a yes/no answer from stdin, working correctly under `Rscript`
#'
#' @param prompt Prompt text to print before reading (no trailing newline
#'   added automatically).
#' @return `TRUE`/`FALSE` for a recognized yes/no answer (case-insensitive
#'   `"y"`/`"yes"` count as yes, anything else typed counts as no), or
#'   `NA` if stdin had nothing to read at all - meaning nobody was there
#'   to answer, not that they declined.
#' @noRd
read_yes_no = function(prompt) {
  answer = read_stdin_line(prompt)
  if (is.na(answer)) return(NA)
  tolower(answer) %in% c("y", "yes")
}
