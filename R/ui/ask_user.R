ask_user = function(msg, options = NULL, datatype = "text", step = "") {
  
  msg = paste(msg, collapse = "\n")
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
