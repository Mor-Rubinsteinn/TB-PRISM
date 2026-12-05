#  Running Trimmomatic quality trimming
#' Run TrimmomaticPE quality trimming for each paired-end sample, writing outputs atomically
#'
#' Restricts `sample_info` and `input_files` to rows/paths that mutually
#' agree (both the sample's raw R1/R2 files must appear in `input_files`,
#' and vice versa), returning early if nothing is left to trim. Builds
#' Trimmomatic's trimming-step argument list from `trim_param`, merging the
#' two separate `SLIDINGWINDOW_Window_length`/`SLIDINGWINDOW_quality_cutoff`
#' config entries into Trimmomatic's own `SLIDINGWINDOW:length:quality`
#' syntax and passing every other entry through as `<name>:<value>`.
#'
#' For each sample, runs `TrimmomaticPE` against a temporary `-baseout` stem
#' and only renames its four output files (`_1P`/`_1U`/`_2P`/`_2U`) into
#' their final names once the run has actually finished successfully. This
#' matters because the caller's "already trimmed" check
#' ([step_quality_trim()]) only verifies that the final files *exist*, not
#' that they're complete - without the temp-then-rename pattern, a process
#' killed mid-run would leave a truncated file directly at the final path,
#' which would then be silently treated as done and never regenerated. 
#' On failure, the temp files are deleted and the pipeline aborts via 
#' [log_abort()].
#'
#' @param input_files Character vector of raw FASTQ file paths available as
#'   input.
#' @param output_dir Directory the trimmed output files are written into.
#' @param sample_info Data frame with per-sample columns `ID`, `LibNumber`,
#'   `R1_raw_file`, and `R2_raw_file`.
#' @param trim_param Named list/vector of Trimmomatic trimming-step
#'   parameters from the pipeline config (see details for the
#'   `SLIDINGWINDOW` special case).
#' @param n_cores Number of threads to pass as `-threads`; only passed if it
#'   resolves to a positive integer.
#' @param step_name Name of the calling pipeline step, used to label any
#'   abort message (default `"Trimmomatic quality trimming"`).
#' @return `NULL`, invisibly. Called for its side effect of writing trimmed
#'   FASTQ files.
#' @noRd
io_run_trimmomatic <- function(input_files,
                               output_dir, 
                               sample_info,
                               trim_param, 
                               n_cores=NULL, 
                               step_name = "Trimmomatic quality trimming") {
  
  sample_info$R1_raw_file = normalizePath(sample_info$R1_raw_file)
  sample_info$R2_raw_file = normalizePath(sample_info$R2_raw_file)
  input_files = normalizePath(input_files)
  sample_info = sample_info[sample_info$R1_raw_file %in% input_files &
                              sample_info$R2_raw_file %in% input_files,]
  input_files = input_files[input_files %in% sample_info$R1_raw_file |
                              input_files %in% sample_info$R2_raw_file]
  
  if (nrow(sample_info) ==0 | length(input_files) == 0)
    return(invisible(NULL))
  
  # Trimming step parameters, shared across all samples (SLIDINGWINDOW is
  # merged from its two separate config entries into Trimmomatic's own
  # SLIDINGWINDOW:length:quality syntax).
  sw_length = "SLIDINGWINDOW_Window_length"
  sw_qc = "SLIDINGWINDOW_quality_cutoff"
  trim_steps = character()
  if (all(c(sw_length, sw_qc) %in% names(trim_param))) {
    trim_steps = c(trim_steps,
                   paste0("SLIDINGWINDOW:", trim_param[[sw_length]], ":", trim_param[[sw_qc]]))
  }
  remaining_param = trim_param[setdiff(names(trim_param), c(sw_length, sw_qc))]
  for (param in names(remaining_param))
    trim_steps = c(trim_steps, paste0(param, ":", remaining_param[[param]]))

  n_cores = suppressWarnings(as.integer(n_cores))
  base_args = "-phred33"
  if (is.numeric(n_cores) && n_cores>0)
    base_args = c(base_args, "-threads", n_cores)

  for (i in seq_len(nrow(sample_info))) {
    r1 = sample_info$R1_raw_file[i]
    r2 = sample_info$R2_raw_file[i]
    stem = paste0(sample_info$ID[i], "_", sample_info$LibNumber[i])
    suffixes = c("_1P", "_1U", "_2P", "_2U")
    final_files = file.path(output_dir, paste0(stem, suffixes, ".fq.gz"))

    # Running Trimmomatic against a temp baseout stem and renaming its
    # four output files into place only once it has actually finished -
    # step_quality_trim()'s "already trimmed" check only verifies that
    # these files *exist*, not that they're complete, so a process kill
    # mid-run leaving a truncated file directly at the final path would
    # be silently treated as done and never regenerated (a real,
    # confirmed occurrence: MTBseq crashed on 13TBS0925 in the
    # 2026-08-30 run because its trimmed files were exactly this kind of
    # truncated leftover).
    tmp_stem = paste0(stem, ".tmp")
    tmp_baseout = file.path(output_dir, paste0(tmp_stem, ".fq.gz"))
    tmp_files = file.path(output_dir, paste0(tmp_stem, suffixes, ".fq.gz"))

    args = c(base_args, shQuote(r1), shQuote(r2), "-baseout", shQuote(tmp_baseout), trim_steps)

    res = io_run_external(trimmomatic_cmd(), c(trimmomatic_mode_arg(), args))
    if (res$status != 0) {
      unlink(tmp_files)
      x = c(r1, r2)
      fastqc_ok = sapply(x, fastq_file_ok)
      if (!all(fastqc_ok)) {
        for (f in x[!fastqc_ok])
          logger::log_warn(paste(f, "is not a valid fastq file"))
        next
      }
      log_abort(step_name = step_name, msg = paste("command failed:\n", res$cmd_str))
    }

    for (j in seq_along(tmp_files))
      file.rename(tmp_files[j], final_files[j])
  }
  invisible(NULL)
}



# The standalone Trimmomatic and some installs provide `TrimmomaticPE`;
# bioconda's package (envs/tbprism-tools.yml) provides one `trimmomatic`
# launcher that takes the mode as its first argument instead. The Docker
# image adds a TrimmomaticPE wrapper, so both work there.
trimmomatic_cmd = function() {
  if (nzchar(Sys.which("TrimmomaticPE")) || !nzchar(Sys.which("trimmomatic")))
    "TrimmomaticPE" else "trimmomatic"
}
trimmomatic_mode_arg = function() {
  if (trimmomatic_cmd() == "trimmomatic") "PE" else character(0)
}
