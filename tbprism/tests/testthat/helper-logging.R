# logger's default appender (appender_console) writes directly via
# cat(..., file = stderr()), which bypasses R's condition system entirely -
# neither expect_message() nor expect_output() can see it. This installs a
# capturing appender for the life of the calling test and restores the
# default afterward, so tests can assert on what got logged.
local_log_capture = function(env = parent.frame()) {
  captured = character()
  logger::log_appender(function(lines) captured <<- c(captured, lines))
  withr::defer(logger::log_appender(logger::appender_console), envir = env)
  function() captured
}
