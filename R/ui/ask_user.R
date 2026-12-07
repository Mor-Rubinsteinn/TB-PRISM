# interactive() reliably tells apart a genuine interactive R session
# (RStudio, a real terminal REPL) from a batch-run one (Rscript, R CMD
# BATCH, Docker) - that part was never in question. What's not true is
# the assumption this function used to make from that: that a
# non-interactive session means nobody is there to answer at all. Under
# Rscript there's no way to make svDialogs (needs a real display) or
# readline() (silently doesn't read stdin there - see read_yes_no.R) work
# regardless, but a real human absolutely can be on the other end of
# stdin (e.g. `docker run -i`) even though interactive() reports FALSE -
# readLines(con = "stdin", n = 1) reads that correctly either way. So:
# interactive() still decides *how* to ask (a GUI popup vs. a stdin
# prompt), not *whether* asking is worth attempting.
# Raises a condition of class "tbprism_ask_user_no_answer", not just a plain
# error via log_abort(): a few call sites (mtb_include_policy,
# comparative_analysis_include_policy, already_in_ca) deliberately want to
# catch specifically this - and only this - failure mode and fall back to a
# policy-specific default instead of aborting the whole run, the same way
# they already did before ask_user() could ask over stdin at all. Every
# other call site doesn't catch this class, so it still propagates up and
# aborts exactly as before.
#
# The condition is signalled once first as a plain condition (not an error),
# so that a call site with a fallback catches it before anything is logged
# and logs its own single warning saying what it does instead. Only when
# nobody catches it does this log the error and the abort line, and stop.
ask_user_no_answer = function(step, msg) {
  full_msg = paste0(
    "This step needs a human decision, but nobody answered:\n", msg,
    "\nIf you're running this in Docker or another batch",
    " context, add -i to `docker run` (or run it from a real",
    " terminal) so there's a real stdin to answer from, or set",
    " the relevant policy parameter in parameters.yml to a",
    " non-interactive value.")
  call = sys.call(-1)
  signalCondition(structure(
    class = c("tbprism_ask_user_no_answer", "condition"),
    list(message = full_msg, call = call)
  ))
  logger::log_error(full_msg)
  logger::log_info(paste("--Abort", step, "---\n \n "))
  stop(structure(
    class = c("tbprism_ask_user_no_answer", "error", "condition"),
    list(message = full_msg, call = call)
  ))
}

# `default`: the answer to use when nobody is there to answer (a run with no
# terminal attached, e.g. `docker run` without -i, or a batch job). Without
# one, an unanswered question stops the run (ask_user_no_answer()); with
# one, the run goes on with that answer and a warning in the log saying so.
# Questions that change shared results or delete data get the answer that
# changes nothing.
ask_user = function(msg, options = NULL, datatype = "text", step = "",
                    default = NULL) {

  msg = paste(msg, collapse = "\n")
  no_answer = function() {
    if (is.null(default)) ask_user_no_answer(step, msg)
    logger::log_warn(paste0(
      "Nobody answered the question above (no terminal attached; add -i to ",
      "`docker run` to answer it yourself). Using the default answer: ",
      if (identical(default, "")) "(blank)" else default))
    default
  }

  if (!is.null(options)) {
    if (interactive()) {
      raw = tryCatch(
        svDialogs::dlgList(options, title = msg)$res,
        error = function(e) {
          cat(msg, "\n")
          for (i in seq_along(options)) cat(i, ":", options[i], "\n")
          idx = suppressWarnings(as.integer(readline("Enter number: ")))
          if (is.na(idx) || idx < 1 || idx > length(options)) stop("Invalid selection.")
          options[idx]
        }
      )
    } else {
      cat(msg, "\n")
      for (i in seq_along(options)) cat(i, ":", options[i], "\n")
      answer = read_stdin_line("Enter number: ")
      if (is.na(answer)) return(no_answer())
      idx = suppressWarnings(as.integer(answer))
      if (is.na(idx) || idx < 1 || idx > length(options)) stop("Invalid selection.")
      raw = options[idx]
    }
    if (length(raw) == 0) log_user_no_choice(step_name = step)
    return(raw)
  }

  if (datatype == "date") {
    if (interactive()) {
      raw = tryCatch(
        svDialogs::dlg_form(title = msg, "Select date:DT" = Sys.Date())$res,
        error = function(e) readline(paste0(msg, " "))
      )
    } else {
      raw = read_stdin_line(paste0(msg, " "))
      if (is.na(raw)) return(no_answer())
    }
    value = suppressWarnings(as.Date(raw))
    if (is.na(value)) stop(paste("Expected a date (YYYY-MM-DD), got:", raw))
    return(value)
  }

  if (interactive()) {
    raw = tryCatch(
      svDialogs::dlgInput(msg)$res,
      error = function(e) readline(paste0(msg, " "))
    )
  } else {
    raw = read_stdin_line(paste0(msg, " "))
    if (is.na(raw)) return(no_answer())
  }
  if (is.null(raw)) stop("No input provided.")

  if (datatype == "number") {
    value = suppressWarnings(as.numeric(raw))
    if (is.na(value)) stop(paste("Expected a number, got:", raw))
    return(value)
  }


  return(raw)
}
