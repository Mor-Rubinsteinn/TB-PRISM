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

  
  # 8 Creating shortcuts for fastq files
  input_files = c(metadata$R1_trimmed, metadata$R2_trimmed)
  new_filenames = fastq_uniformat(input_files, patterns = config$filename_patterns)
  imported_files <- io_import_files(
    input_files = input_files,
    destination_dir = file.path(project_dir),
    destination_filenames = new_filenames,
    mode = config$parameters$import_mode,
    step_name = step_name
  )
  
  
  # 9. Running sample-specific steps of MTBseq
  
  # Checking if MTBseq output files already exists. If only some of them do,
  # which TBstep do we need to run. 
  
  # For each sample, which sample-specific TBstep (if any) was not completed yet 
  single_sample_step = get_step_per_sample(metadata = metadata, 
                                           mtbseq_steps = mtbseq_steps, 
                                           mtbseq_dir = mtbseq_dir)
  
  
  if (is.data.frame(single_sample_step) && nrow(single_sample_step) >0) {
    
    # Cleaning remaining files from unfinished steps
    clean_unfinished_TBstep(single_sample_step, mtbseq_steps, mtbseq_dir, step_name)
    
    # Running MTBseq steps that are still missing, each step only on the sub-set
    # of samples where this step needs to run
    next_steps = intersect(mtbseq_steps$TBstep, single_sample_step$TBstep)
    for (TBstep in next_steps) {
      io_write_tsv(df = single_sample_step[single_sample_step$TBstep == TBstep, 1:2], 
                   filename = file.path(mtbseq_dir, "tmp_sampleid_4_mtbseq"), col.names = F)
      i = which(mtbseq_steps$TBstep == TBstep)
      step_index = min(i):max(which(mtbseq_steps$comperative_analysis == "input"))
      for (current_step in unique(mtbseq_steps$TBstep[step_index])) {
        x = io_run_mtbseq(TBstep = current_step,
                          n_cores = get_n_cores(config$parameters$nc),
                          sampleidfile = file.path(mtbseq_dir, "tmp_sampleid_4_mtbseq"), 
                          continue = FALSE 
        )
      }
    }
  }
  
  
  # 10. Running TBstats and TBstrains
  missing_TBstep = tbstep_missing(mtbseq_dir = mtbseq_dir,
                          metadata = metadata, 
                          mtbseq_steps = mtbseq_steps, 
                          step_name = step_name)
  if ("TBstats" %in% missing_TBstep) {
    x = io_run_mtbseq(TBstep = "TBstats",
                      n_cores = get_n_cores(config$parameters$nc),
                      continue = FALSE,
                      sampleidfile = sampleidfile)
  }
  if ("TBstrains" %in% missing_TBstep) {
    x = io_run_mtbseq(TBstep = "TBstrains",
                      n_cores = get_n_cores(config$parameters$nc),
                      continue = FALSE,
                      sampleidfile = sampleidfile)
  }
  
  
  logger::log_info("\n")
  return(invisible())
}


