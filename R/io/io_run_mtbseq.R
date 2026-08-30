#' Run one MTBseq CLI step, translating R arguments into MTBseq's own command-line flags
#'
#' Builds an `MTBseq --step <TBstep> [flags...]` invocation and runs it via
#' [io_run_external()] inside the given conda environment. Every optional
#' parameter besides `TBstep`/`continue`/`n_cores`/`env` defaults to `NULL`
#' and, when left `NULL`, is simply omitted from the command line so MTBseq
#' falls back to its own built-in default for that flag; only parameters
#' the caller explicitly sets are passed through. On failure, logs MTBseq's
#' captured output and aborts (via [log_abort()]) with a hint to check that
#' the conda environment was activated - a very common cause of MTBseq
#' "command not found"-style failures.
#'
#' @param TBstep Which MTBseq step to run (its `--step` flag), default
#'   `"TBfull"`.
#' @param sampleidfile Optional path to a sample ID list file (`--samples`).
#' @param continue If `TRUE` (default), pass `--continue` so MTBseq resumes/
#'   skips already-completed work instead of restarting from scratch.
#' @param ref Optional reference genome identifier (`--ref`).
#' @param n_cores Number of threads (`--threads`); only passed if greater
#'   than 1.
#' @param env Name of the conda environment MTBseq is installed in (default
#'   `"bioconda"`), passed to [io_run_external()].
#' @param project_name Optional MTBseq project name (`--project`).
#' @param window Optional MTBseq window-size parameter (`--window`).
#' @param distance Optional MTBseq clustering distance parameter
#'   (`--distance`).
#' @param mincovf Optional minimum forward-strand coverage (`--mincovf`).
#' @param mincovr Optional minimum reverse-strand coverage (`--mincovr`).
#' @param minphred Optional minimum Phred quality score (`--minphred`).
#' @param minfreq Optional minimum variant frequency (`--minfreq`).
#' @param unambig Optional unambiguous-base threshold (`--unambig`).
#' @param quiet Optional value for MTBseq's `--quiet` flag.
#' @param help Optional value for MTBseq's `--help` flag.
#' @param version Optional value for MTBseq's `--version` flag.
#' @param check Optional value for MTBseq's `--check` flag.
#' @return The command string that was run (`res$cmd_str` from
#'   [io_run_external()]).
#' @noRd
io_run_mtbseq = function(TBstep = "TBfull",
                         sampleidfile = NULL,
                         continue = TRUE,
                         ref = NULL,
                         n_cores = 1,
                         env = "bioconda",
                         project_name = NULL, 
                         window = NULL, 
                         distance = NULL, 
                         mincovf = NULL, 
                         mincovr = NULL, 
                         minphred = NULL, 
                         minfreq = NULL, 
                         unambig = NULL, 
                         quiet = TRUE, 
                         help = NULL, 
                         version = NULL, 
                         check = NULL
) {
  cmd = "MTBseq"
  args = c("--step", TBstep)

  if (length(sampleidfile) >0)
    args = c(args, "--samples", shQuote(sampleidfile))

  if (continue)
    args = c(args, "--continue")

  if (length(ref) >0)
    args = c(args, "--ref", shQuote(ref))

  if (length(n_cores) >0 && n_cores >1)
    args = c(args, "--threads", n_cores)

  if (length(project_name) >0)
    args = c(args, "--project", shQuote(project_name))

  if (length(window) >0 && !is.na(window))
    args = c(args, "--window", window)

  if (length(distance))
    args = c(args, "--distance", distance)


  if (length(mincovf) >0) args = c(args, "--mincovf", mincovf)

  if (length(mincovr) >0) args = c(args, "--mincovr", mincovr)

  if (length(minphred) >0) args = c(args, "--minphred", minphred)

  if (length(minfreq) >0) args = c(args, "--minfreq", minfreq)

  if (length(unambig) >0) args = c(args, "--unambig", unambig)

  if (quiet) args = c(args, "--quiet")

  if (length(help) >0) args = c(args, "--help", help)

  if (length(version) >0) args = c(args, "--version", version)

  if (length(check) >0) args = c(args, "--check", check)

  res = io_run_external(cmd, args, env = env, stdout = TRUE, stderr = TRUE)

  if (res$status != 0) {
    logger::log_warn(paste(res$output, collapse = "\n"))
    log_abort(step_name = "MTBseq",
              msg = paste0("\n### Could not run ", res$cmd_str,
                           ". Did you remember to activate the conda environment? ###\n"))
  }

  return(res$cmd_str)
}
