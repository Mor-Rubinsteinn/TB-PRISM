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
#' @param project_dir Path to this sequencing run's project directory.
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
    # ask_user() can genuinely ask over stdin even when interactive() is
    # FALSE (e.g. `docker run -i`) - see ask_user.R - so this always tries
    # asking rather than assuming a non-interactive session means nobody's
    # there. If nobody actually answers within the timeout, falling back to
    # "skip" - the same as if that had been configured - rather than
    # aborting the whole run over samples that only failed a QC cutoff.
    samples2take = switch(mtb_include_policy,
                          skip = metadata$ID[good],
                          takeall = metadata$ID,
                          quit = quit(),
                          ask_user = tryCatch(
                            ask_user_mtbseq_samples(id = metadata$ID,
                                                    good = good,
                                                    failed_msg = failed),
                            tbprism_ask_user_no_answer = function(e) {
                              logger::log_warn(paste(c(
                                "mtb_include_policy is 'ask_user' but nobody",
                                "answered; skipping the samples that failed QC",
                                "instead:", metadata$ID[!good]), collapse = "\n"))
                              metadata$ID[good]
                            }),
                          stop("Invalid mtb_include_policy: ", mtb_include_policy)
    )
  } else samples2take = metadata$ID
  
  if (length(samples2take) ==0) {
    logger::log_info("No samples to run MTBseq on.\n")
    return(invisible())
  }
  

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

    # The reference MTBseq's own TBbwa/TBrefine/TBpile/TBlist/TBvariants
    # steps align/call against - io_run_bwa_dedup()'s output below must be
    # a drop-in replacement for TBrefine's, so it has to use this same,
    # already-indexed copy rather than a separate one.
    ref = io_mtbseq_ref_path(config$filenames$ref_genome)
    gatk_bam_dir = file.path(mtbseq_dir, mtbseq_steps$dir[mtbseq_steps$TBstep == "TBrefine"])
    bam_dir = file.path(mtbseq_dir, mtbseq_steps$dir[mtbseq_steps$TBstep == "TBbwa"])
    io_create_dirs(gatk_bam_dir)
    io_create_dirs(bam_dir)

    # MTBseq's --step doesn't run just one step: it starts there and falls
    # straight through every step after it (skipping whatever --continue
    # finds already done), all the way to the end of the pipeline - there
    # is no way to ask it to stop early. So each batch below needs exactly
    # ONE io_run_mtbseq() call, at its earliest unfinished step; calling it
    # again for every later step name (as this loop used to) was always
    # redundant - each extra call just found nothing left to do and
    # returned immediately. Note this means a single call here can also
    # end up running TBstats/TBstrains ahead of step 10 below - harmless
    # (--continue skips whatever's already done either way) but worth
    # knowing.
    #
    # Deliberately not passing --samples here (see io_run_mtbseq() call
    # below): --samples has no effect on TBbwa through TBstrains at all -
    # MTBseq's own script never passes $samples into any of those steps'
    # subroutines, only reading it once execution reaches TBjoin. Passing
    # it here would make every batch also actually run the slow
    # Joint/Amend/Groups steps as an unwanted side effect of falling
    # through past TBstats/TBstrains; run_comparative_analysis() is what's
    # meant to trigger those deliberately, later, on a curated sample set.
    for (TBstep in intersect(mtbseq_steps$TBstep, single_sample_step$TBstep)) {
      samples_this_batch = single_sample_step[single_sample_step$TBstep == TBstep, 1:2]

      if (TBstep %in% c("TBbwa", "TBrefine")) {
        log_abort(step_name = step_name, msg = paste(
          "Found no bam files for one or more samples. Reads need to be",
          "mapped to the reference genome (step_map()) before running MTBseq."))
       }

      # continue = TRUE (MTBseq's --continue) is required, not optional:
      # MTBseq's own main script hard-exits ("if ($continue == 0 && $step
      # ne 'TBfull') { exit 1; }") for every step past TBbwa/TBfull unless
      # --continue is passed - confirmed by direct reproduction. Without
      # it, this call would abort the whole pipeline with a misleading
      # "did you activate the conda environment?" message that has
      # nothing to do with the real cause.
      x = io_run_mtbseq(TBstep = TBstep,
                        n_cores = get_n_cores(config$parameters$nc),
                        continue = TRUE
      )
    }
  }
  
  
  # 10. Running TBstats and TBstrains
  # No --samples here either, and for the same reason as the per-batch loop
  # above: TBstats/TBstrains ignore it entirely, but --step doesn't stop at
  # either one - it falls straight through to TBjoin/Amend/Groups, which
  # would then actually run (instead of being skipped) if --samples were
  # given.
  missing_TBstep = tbstep_missing(mtbseq_dir = mtbseq_dir,
                          metadata = metadata,
                          mtbseq_steps = mtbseq_steps,
                          step_name = step_name)
  # Unlike the per-sample steps above, TBstats/TBstrains each write one
  # file shared across every sample ever processed in this mtbseq_dir -
  # MTBseq appends into it rather than regenerating it from scratch, so an
  # existing file left in place before a rerun (e.g. one that
  # all_id_in_tbstat_tbstrain() has just flagged as not actually complete
  # for every current sample) risks accumulating duplicate rows for a
  # sample rather than getting a clean one. Removing it first forces
  # MTBseq to write a fresh file.
  if ("TBstats" %in% missing_TBstep) {
    old_stat_files = io_list_input_files(
      file.path(mtbseq_dir,
                mtbseq_steps$dir[mtbseq_steps$TBstep == "TBstats"]),
      patterns = mtbseq_steps$file_pattern[mtbseq_steps$TBstep == "TBstats"],
      step_name = step_name)
    io_file_remove(old_stat_files)
    x = io_run_mtbseq(TBstep = "TBstats",
                      n_cores = get_n_cores(config$parameters$nc),
                      continue = TRUE)
  }
  if ("TBstrains" %in% missing_TBstep) {
    old_stat_files = io_list_input_files(
      file.path(mtbseq_dir,
                mtbseq_steps$dir[mtbseq_steps$TBstep == "TBstrains"]),
      patterns = mtbseq_steps$file_pattern[mtbseq_steps$TBstep == "TBstrains"],
      step_name = step_name)
    io_file_remove(old_stat_files)
    x = io_run_mtbseq(TBstep = "TBstrains",
                      n_cores = get_n_cores(config$parameters$nc),
                      continue = TRUE)
  }
  
  
  logger::log_info("\n")
  return(invisible())
}


