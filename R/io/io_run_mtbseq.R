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
  # MTBseq's own script only creates its ten step-output directories (Bam,
  # GATK_Bam, Mpileup, Position_Tables, Called, Statistics, Joint, Amend,
  # Classification, Groups) as a side effect of the TBbwa/TBfull code path -
  # --step uses a Perl `goto` to jump straight to whichever label was named,
  # skipping that whole mkdir block for every other step. Since this
  # pipeline frequently enters MTBseq later than TBbwa (TBpile after our own
  # io_run_bwa_dedup(), TBjoin from run_comparative_analysis(), ...),
  # MTBseq would otherwise abort the first time it hits a directory nobody
  # created - confirmed by reproduction (TBpile: "Can't open directory
  # .../Mpileup"). Created relative to getwd(), the same cwd MTBseq itself
  # resolves as $W_dir. A no-op wherever TBbwa/TBfull already did this.
  io_create_dirs(getwd(), subdirs = c("Bam", "GATK_Bam", "Mpileup",
                                      "Position_Tables", "Called", "Statistics",
                                      "Joint", "Amend", "Classification", "Groups"))

  # MTBseq's own generic "nothing to do here" exit code is a bare `exit 1`,
  # reused throughout the script for many different early-exit conditions -
  # including the one this pipeline deliberately relies on: reaching TBjoin
  # with no --samples given (its own "Skipping Joint analysis. No samples
  # defined for joint analysis." branch), which lets step_MTBseq.R's
  # per-batch calls fall through past TBstats/TBstrains without paying for
  # the slow Joint/Amend/Groups steps every time. Since the same exit code
  # also covers real failures (e.g. a missing output directory), status
  # alone can't tell them apart - and with --quiet (always passed below),
  # that confirming message goes only to MTBseq's own per-run dated log
  # file, not to the stdout/stderr res$output captures. So on failure,
  # below reads just the portion of that log file this call appended, to
  # confirm this was that specific, expected case before treating a
  # non-zero exit as anything other than a real error.
  mtbseq_log_pattern = paste0("^MTBseq_", format(Sys.Date(), "%Y-%m-%d"), "_",
                              Sys.getenv("USER"), "\\.log$")
  prior_log = list.files(getwd(), pattern = mtbseq_log_pattern, full.names = TRUE)
  prior_log_nlines = if (length(prior_log) == 1) length(readLines(prior_log, warn = FALSE)) else 0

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
    this_run_log = character(0)
    new_log = list.files(getwd(), pattern = mtbseq_log_pattern, full.names = TRUE)
    if (length(new_log) == 1) {
      all_lines = readLines(new_log, warn = FALSE)
      if (length(all_lines) > prior_log_nlines)
        this_run_log = all_lines[(prior_log_nlines + 1):length(all_lines)]
    }
    skipped_joint_for_no_samples = length(sampleidfile) == 0 && any(grepl(
      "Skipping Joint analysis. No samples defined for joint analysis.",
      this_run_log, fixed = TRUE))

    if (skipped_joint_for_no_samples) {
      logger::log_info(paste0("MTBseq (", TBstep, ") reached TBjoin with no --samples given - ",
                              "Joint/Amend/Groups intentionally skipped, not a failure."))
      return(res$cmd_str)
    }

    logger::log_warn(paste(res$output, collapse = "\n"))
    log_abort(step_name = "MTBseq",
              msg = paste0("\n### Could not run ", res$cmd_str,
                           ". Did you remember to activate the conda environment? ###\n"))
  }

  return(res$cmd_str)
}
