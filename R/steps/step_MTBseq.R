#' Map reads and call variants with MTBseq
#'
#' Filters samples by FastQC sequence quantity/quality and Kraken2 taxonomy
#' cutoffs, then runs MTBseq to align reads to the H37Rv reference genome,
#' call variants, and (optionally) perform comparative analysis. Samples that
#' fail QC are handled according to `config$parameters$mtb_include_policy`.
#' Already-completed MTBseq steps are detected and skipped automatically.
#'
#' @param config Named list of pipeline configuration loaded from the YAML
#'   files in `inst/dependencies/` (see [load_config()]).
#' @param mtbseq_steps `data.frame` describing the ordered MTBseq steps and
#'   their expected output files, as read from `MTBseq_steps.tsv`.
#'
#' @return Invisibly returns `NULL`.
#' @export
step_MTBseq <- function(config,
                        mtbseq_steps,
                        project_dir) {
  step_name = "Step: MTBseq"

  # 1. Get metadata
  metadatafile = file.path(project_dir,
                           config$filenames$metadata)
  metadata = io_read_table(filename = metadatafile)

  # 2. Validate inputs
  input_files <- io_list_input_files(c(metadata$R1_trimmed, metadata$R2_trimmed),
                                     config$filename_patterns$fastq_patterns,
                                     step_name = step_name)

  # 3. Create MTBseq directory
  mtbseq_dir = normalizePath(file.path(project_dir,
                                       config$dirs$this_project$mtbseq_dir))
  io_create_dirs(mtbseq_dir)

  #### Which samples meet the cutoffs and are recommended for taking: ####

  # 4. Marking samples not suitable for MTBseq based on fastqc results
  fastqc_dir = normalizePath(file.path(project_dir,
                                       config$dirs$this_project$fastqc_dir))
  multiqc_dir = io_list_input_files(fastqc_dir,
                                    patterns = config$dirs$this_project$multiqc_dir,
                                    step_name = step_name)
  multiqc_statfile = normalizePath(file.path(multiqc_dir,
                                             config$filenames$multiqc_stat))
  if (length(multiqc_statfile) > 1)
    multiqc_statfile = multiqc_statfile[1]
  qc_stat = io_read_table(multiqc_statfile)
  multiqc_cutoffs = config$parameters$cutoffs$mtbseq$fastqc
  x = check_qc(metadata = metadata,
               qc_stat = qc_stat,
               qc_cutoffs = multiqc_cutoffs,
               fastq_patterns = config$filename_patterns$fastq_patterns)
  # Which samples meet the cutoffs and are recommended for taking:
  good = x$good  # Good samples
  failed = x$failed # The reason why bad samples failed

  # 5. Marking samples not suitable for MTBseq based on kraken2 results
  kraken_summaryfile = normalizePath(
    file.path(project_dir,
              config$dirs$this_project$read_taxonomy_dir,
              config$filenames$kraken_summary$summary_file))

  kraken_summary = io_read_table(kraken_summaryfile)
  x = is_mtbc(metadata,
              kraken_summary,
              config$parameters$cutoffs$mtbseq$kraken)
  good = good & x$good
  failed = paste(failed, x$failed)
  failed <- failed |>
    stringr::str_remove("^ +") |>
    stringr::str_remove(" +$")
  # Informing the user
  if (sum(good) >0) {
    c("Samples meeting criteria for MTBseq:", metadata$ID[good]) |>
      paste(collapse = "\n") |>
      logger::log_info()
  }
  if (sum(!good) >0) {
    x = paste(metadata$ID[!good], failed[!good], sep = ": ")
    c("Samples not meeting criteria for MTBseq:", x) |>
      paste(collapse = "\n") |>
      logger::log_info()
  }
  
  metadata$Failed_reason = failed
  io_write_tsv(df = metadata, filename = metadatafile)

  # 6. Deciding whether to include samples that were marked not suitable
  if (sum(!good) >0) {
    mtb_include_policy = config$parameters$mtb_include_policy
    # A human isn't there to answer in a non-interactive (batch/HPC)
    # session, so falling back to "skip" - the same as if that had been
    # configured - rather than aborting the whole run over samples that
    # only failed a QC cutoff.
    if (mtb_include_policy == "ask_user" && !interactive()) {
      logger::log_warn(paste(c(
        "mtb_include_policy is 'ask_user' but this session is not",
        "interactive; skipping the samples that failed QC instead of asking:",
        metadata$ID[!good]), collapse = "\n"))
      mtb_include_policy = "skip"
    }
    samples2take = switch(mtb_include_policy,
                          skip = metadata$ID[good],
                          takeall = metadata$ID,
                          quit = quit(),
                          ask_user = ask_user_mtbseq_samples(id = metadata$ID,
                                                             good = good,
                                                             failed_msg = failed),
                          stop("Invalid mtb_include_policy: ", mtb_include_policy)
    )
  } else samples2take = metadata$ID

  # 7. Creating sampleid file
  metadata = metadata[metadata$ID %in% samples2take, ]
  sampleidfile = file.path(mtbseq_dir,
                           config$filenames$mtbseq_sampleid)

  io_write_tsv(df = metadata[, c("ID", "LibNumber")],
               filename = sampleidfile,
               col.names = FALSE)

  # 8. Checking if MTBseq output files already exists. If only some of them do,
  # which TBstep should we need to run. If all of them do, getting NULL
  # If we already have Position tables and Called file, we don't need the previous
  
  x = sample_tbstep(metadata = metadata, mtbseq_steps = mtbseq_steps, 
                    mtbseq_dir = mtbseq_dir)
  TBstep = x$TBstep
  TBcomplete = x$TBcomplete
  if (length(TBstep) == 0 || TBstep %in% c("TBjoin", "TBamend", "TBgroups")) {
    logger::log_info("No need to run MTBseq again.\n\n")
    return(invisible())
  }
 
  
  if (TBstep == "TBbwa")
    TBstep = "TBfull"
  

  # 9. Removing existing shortcuts for any sample that isn't part of this
  # run's remaining-to-do batch: either it's not in the current metadata at
  # all (excluded by mtb_include_policy this time, or dropped since a
  # previous run), or its MTBseq steps are already complete. MTBseq is not
  # given an explicit --samples list; rather, it discovers samples from
  # which shortcuts are physically present, so any leftover shortcut here
  # would get picked up and (re)processed even though it shouldn't be.

  # Samples which we still need to run
  metadata = metadata[!TBcomplete, ]
  ID_Lib = paste(metadata$ID, metadata$LibNumber, sep = "_")
  existing_shortcuts = io_list_input_files(project_dir,
                                           config$filename_patterns$fastq_patterns,
                                           step_name = step_name)
  if (length(existing_shortcuts) > 0) {
    fq_info = parse_fastq_filenames(existing_shortcuts, config$filename_patterns$fastq_patterns)
    fq_info$LibNumber[fq_info$LibNumber == ""] = "X"
    existing_ID_Lib = paste(fq_info$ID, fq_info$LibNumber, sep = "_")
    orphaned = existing_shortcuts[!existing_ID_Lib %in% ID_Lib]
    if (length(orphaned) > 0)
      io_remove_symlinks(orphaned, step_name = step_name)
  }

  # 10. Creating shortcuts for fastq files
  input_files = c(metadata$R1_trimmed, metadata$R2_trimmed)
  new_filenames = fastq_uniformat(input_files, patterns = config$filename_patterns)
  imported_files <- io_import_files(
    input_files = input_files,
    destination_dir = file.path(project_dir),
    destination_filenames = new_filenames,
    mode = config$parameters$import_mode,
    step_name = step_name
  )

  # 11. Running MTBseq
  continue = TRUE
  
  x = io_run_mtbseq(TBstep = TBstep,
                    n_cores = get_n_cores(config$parameters$nc),
                    continue = continue)
  
  logger::log_info("\n")
  return(invisible())
}


