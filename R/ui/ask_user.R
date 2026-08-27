ask_user = function(msg, options = NULL, datatype = "text", step = "") {

  msg = paste(msg, collapse = "\n")

  # In a non-interactive session (a batch/HPC job, Rscript with no TTY)
  # there is nobody to answer, and the various fallbacks below behave
  # inconsistently without a real interactive backend: svDialogs can throw,
  # return silently, or fall through to readline(), which itself returns
  # "" immediately instead of blocking. Failing loudly up front - the same
  # way every other config-driven decision point in this pipeline does -
  # is far more predictable than relying on any of those fallbacks.
  if (!interactive()) {
    log_abort(step_name = step,
              msg = paste0(
                "This step needs a human decision, but R is running ",
                "non-interactively so nobody can answer:\n", msg,
                "\nSet the relevant policy parameter in parameters.yml to ",
                "a non-interactive value, or run this step interactively."))
  }

  if (!is.null(options)) {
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
    # if (length(raw) == 0) stop("No option selected.")
    if (length(raw) == 0) log_user_no_choice(step_name = step)
    return(raw)
  }
  
  if (datatype == "date") {
    raw = tryCatch(
      svDialogs::dlg_form(title = msg, "Select date:DT" = Sys.Date())$res,
      error = function(e) readline(paste0(msg, " "))
    )
    value = suppressWarnings(as.Date(raw))
    if (is.na(value)) stop(paste("Expected a date (YYYY-MM-DD), got:", raw))
    return(value)
  }

  raw = tryCatch(
    svDialogs::dlgInput(msg)$res,
    error = function(e) readline(paste0(msg, " "))
  )
  if (is.null(raw)) stop("No input provided.")

  if (datatype == "number") {
    value = suppressWarnings(as.numeric(raw))
    if (is.na(value)) stop(paste("Expected a number, got:", raw))
    return(value)
  }


  return(raw)
}
