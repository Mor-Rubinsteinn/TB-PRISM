# Functions for writing log files.

# Preventing log files to take too much disk space. The default init_logging()
# runs this at TRACE level, the most verbose setting, over what's meant to be
# an hours-long unattended pipeline run - 20MB is enough headroom for a full
# run's worth of TRACE output without rotating away useful history every time
# (0.1MB, the previous default, is exceeded within minutes of any real run).
rotate_log <- function(logfile, max_size_mb = 20, backups = 5) {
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

  # run_step() below already logs every error it catches (with dedup logic
  # of its own) before re-throwing it, so this top-level handler - which
  # every re-thrown error eventually reaches - would otherwise log the
  # same failure a second time, noisier, via geterrmessage(). It skips its
  # own logging when run_step() already set this flag, but still logs (as
  # a safety net) any error that occurs outside of run_step() entirely.
  options(tbprism_error_logged = FALSE)
  options(error = function() {
    if (!isTRUE(getOption("tbprism_error_logged")))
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
  logger::log_layout(logger::layout_glue_generator(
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
       if (length(grep("log_abort", as.character(e$call))) == 0)
         logger::log_error(paste("Error in", step_name, ":", e$message))
      logger::log_info("Aborting pipeline.")
      options(tbprism_error_logged = TRUE)
      stop(e)
    }
  )
}

log_user_no_choice = function(step_name = "") {
  stop("Error: Nothing chosen\n")
}

log_abort = function(step_name = "", msg="", error = T) {
  if (error) logger::log_error(msg) else logger::log_info(msg)
  logger::log_info(paste("--Abort", step_name, "---\n \n "))
  stop("")
}

# Adding a title with pipeline name and version:
piplinetitle = "TB-PRISM: TB Pipeline for Resistance Inference and Spread Monitoring"
log_title = function(logtitle=piplinetitle) {
  sep <- strrep("=", 70)
  logger::log_info(sep)
  logger::log_info(logtitle)
  logger::log_info(sep)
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