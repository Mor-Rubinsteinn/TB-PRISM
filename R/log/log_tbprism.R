# Functions for writing log files.

# Preventing log files to take too much disk space
rotate_log <- function(logfile, max_size_mb = 0.1, backups = 5) {
  if (!file.exists(logfile)) return()
  
  size_mb <- file.info(logfile)$size / (1024^2)
  
  if (size_mb >= max_size_mb) {
    timestamp <- format(Sys.time(),  "%Y-%m-%d_%H-%M-%S")
    rotated <- paste0(logfile, ".", timestamp)
    file.rename(logfile, rotated)
    
    
    # Keep only the newest N backups
    logs <- sort(Sys.glob(paste0(logfile, ".*")), decreasing = TRUE)
    if (length(logs) > backups) {
      unlink(logs[(backups+1):length(logs)])
    }
  }
}


session_info = function() {
  si = capture.output(sessionInfo())
  si = gsub("^ +", "", si)
  si = gsub("^\\[[0-9]+\\]", "", si)
  si = gsub("^ *", "", si)
  si = gsub(" +$", "", si)
  return(si)
}

log_run_header <- function(title, version = NULL) {
  sep = strrep("=", 70)
  logger::log_info(sep)
  logger::log_info(title)
  if (!is.null(version)) {
    logger::log_info("Version: {version}")
  }
  logger::log_info(sep)
}

init_logging <- function(logfile = NULL, level = "TRACE") {
  
  options(error = function() {
    logger::log_error("Unhandled error occurred")
    logger::log_error(geterrmessage())
    quit(status = 1)
  })

  if (is.null(logfile)) {
    user = Sys.info()[["user"]]
    logfile = paste0("TB-PRISM_", user, ".log")
  }
  rotate_log(logfile)
  
  # Set log level
  logger::log_threshold(level)
  
  # Add timestamp + level + message format
  logger::log_layout(layout_glue_generator(
    format = "[{format(time, '%Y-%m-%d %H:%M:%S')}] {toupper(level)}: {msg}"
  ))
  
  # Write logs to file (overwrite or append)
  logger::log_appender(logger::appender_tee(logfile, append = T))
  
  return(logfile)
}

run_step <- function(step_name, expr) {
  logger::log_info(paste("=== START:", step_name, "==="))
  
  tryCatch(
    {
      result <- expr()
      logger::log_info(paste("=== END:", step_name, "(SUCCESS) ==="))
      return(result)
    },
    error = function(e) {
      logger::log_error(paste("Error in", step_name, ":", e$message))
      logger::log_error("Aborting pipeline.")
      stop(e)
    }
  )
}

log_user_no_choice = function(step_name = "") {
  logger::log_error("User made no valid chioce.")
  logger::log_info(paste("---- Abort", step_name, "----\n \n "))
  stop("Error: Nothing chosen\n")
}

log_abort = function(step_name = "", msg="", error = T) {
  cat("\n\n", msg, "\n\n", sep="")
  if (error) logger::log_error(msg) else logger::log_info(msg)
  logger::log_info(paste("--Abort", step_name, "---\n \n "))
  quit("no", runLast = FALSE)
}

# Adding a title with pipeline name and version:
piplinetitle = "TB-PRISM: TB Pipeline for Resistance Inference and Spread Monitoring"
log_title = function(logtitle=piplinetitle) {
  sep <- strrep("=", 70)
  logger::log_info(sep)
  logger::log_info(logtitle)
  logger::log_info(sep)
}

# Check if the log file contains a title for the pipeline. 
# Adding if not
check_title = function(logfile, logtitle=piplinetitle) {
  if (!file.exists(logfile)) {
    log_title(logtitle)
    return(NULL)
  } 
  x = readLines(logfile)
  i = grep(logtitle, x)
  if (length(i) ==0) {
    log_title(logtitle)
    return(NULL)
  }
  i = i[length(i)]
  if (i == length(x)) {
    log_title(logtitle)
    return(NULL)
  }
}

log_start_step = function(step_name, script_name) {
  logfile = init_logging()
  # check_title(logfile)
  log_title(piplinetitle)
  logger::log_info("\n\n")

  logger::log_info(paste0("-----", step_name, "-----"))
  logger::log_info(paste("Script name:", script_name))
  logger::log_info("")
  
  # R session info
  logger::log_info("--- Session Info ---")
  si = session_info()
  si[length(si)] = paste0(si[length(si)], "\n")
  for (x in si) {
    logger::log_info(x)
    logger::log_info("----------------")
    logger::log_info("")
  }
}

lower_first_letter = function(mystring) {
  if (nchar(mystring)<=1) return(tolower(mystring))
  x1 = tolower(substr(mystring, 1, 1))
  x2 = substr(mystring, 2, nchar(mystring))
  paste0(x1, x2)
}

log_finish_step = function(step_name) {
  step_name = lower_first_letter(step_name)
  logger::log_info("")
  logger::log_info(paste("---Finished", step_name, "---\n"))
}