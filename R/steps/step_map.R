#' Map reads to reference genome
#'
#'
#' Filters samples by FastQC sequence quantity/quality and Kraken2 taxonomy
#' cutoffs, then maps (aligns) reads to the H37Rv reference genome. 
#' Samples that do not meet filter cutoffs are handled according to 
#' `config$parameters$mtb_include_policy`.
#' Already-mapped files are detected and skipped automatically.
#'
#' Instead of using MTBseq's own mapping and refining, using a faster method,
#' without the GATK indel realignment/BQSR/PrintReads (MTBseq's single slowest
#' step). The output is written directly as "*.gatk.bam" in GATK_Bam/, so
#' MTBseq picks up cleanly starting at TBpile below. See io_run_bwa_dedup().
#' 
#' @param config Named list of pipeline configuration loaded from the YAML
#'   files in `inst/dependencies/` (see [load_config()]).
#' @param mtbseq_steps `data.frame` describing the ordered MTBseq steps and
#'   their expected output files, as read from `MTBseq_steps.tsv`.
#' @param project_dir Path to this sequencing run's project directory.
#'
#' @return Invisibly returns `NULL`.
#' @export
step_map <- function(config,
                     mtbseq_steps,
                     project_dir) {
  step_name = "Step: Mapping to H37Rv reference genome"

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

  
  # 8.  Checking if the alinement bam files already exist. get_step_per_sample()
  # must be called with the FULL mtbseq_steps table, not just the TBbwa/TBrefine
  # rows: get_sample_tbstep() decides "is this sample fully done" by checking
  # the comperative_analysis == "input" steps (TBjoin/TBamend/TBgroups) first,
  # and falls back to `all(complete)` over an empty set (which is TRUE in R)
  # when none of the rows it's given have that tag - passing just the
  # TBbwa/TBrefine subset made every sample look "already mapped" even with
  # zero bam files on disk, confirmed directly against an empty output dir.
  map_step = mtbseq_steps[mtbseq_steps$file_type == "bam",]
  full_single_sample_step = get_step_per_sample(
    metadata = metadata,
    mtbseq_steps = mtbseq_steps,
    mtbseq_dir = mtbseq_dir)
  single_sample_step = if (is.data.frame(full_single_sample_step))
    full_single_sample_step[full_single_sample_step$TBstep %in% map_step$TBstep, ]
  else NULL

  if (!is.data.frame(single_sample_step) || nrow(single_sample_step) ==0) {
    logger::log_info("All samples were already mapped to H37Rv.")
    return(invisible())
  }
  
  
  # 9. Creating shortcuts for fastq files
  input_files = c(metadata$R1_trimmed, metadata$R2_trimmed)
  new_filenames = fastq_uniformat(input_files, patterns = config$filename_patterns)
  imported_files <- io_import_files(
    input_files = input_files,
    destination_dir = file.path(project_dir),
    destination_filenames = new_filenames,
    mode = config$parameters$import_mode,
    step_name = step_name
  )
  
  # 10. Creating ouptput dirs
  gatk_bam_dir = file.path(mtbseq_dir, mtbseq_steps$dir[mtbseq_steps$TBstep == "TBrefine"])
  bam_dir = file.path(mtbseq_dir, mtbseq_steps$dir[mtbseq_steps$TBstep == "TBbwa"])
  io_create_dirs(gatk_bam_dir)
  io_create_dirs(bam_dir)
  
  # 11. Cleaning remaining files from unfinished steps
  clean_unfinished_TBstep(single_sample_step, map_step, mtbseq_dir, step_name)

  # 12. Mapping
  ref = io_mtbseq_ref_path(config$filenames$ref_genome)
   
  for (my_step in intersect(map_step$TBstep, single_sample_step$TBstep)) {
    samples_this_batch = single_sample_step[single_sample_step$TBstep == my_step, 1:2]
    batch_key = paste(samples_this_batch$ID, samples_this_batch$LibNumber)
    batch_meta = metadata[paste(metadata$ID, metadata$LibNumber) %in% batch_key, ]
    for (j in seq_len(nrow(batch_meta))) {
      gatk_bam_path = io_run_bwa_dedup(id = batch_meta$ID[j], lib = batch_meta$LibNumber[j],
                       r1 = batch_meta$R1_trimmed[j], r2 = batch_meta$R2_trimmed[j],
                       ref = ref, output_dir = gatk_bam_dir,
                       n_cores = get_n_cores(config$parameters$nc),
                       step_name = step_name)

      # TBstats (TBstats.pm) reads Bam/<id>_<lib>.bam directly via
      # `samtools flagstat` for its "Total Reads"/"Mapped Reads" columns
      # - a file TBbwa would normally have written, which we never do
      # since io_run_bwa_dedup() replaces TBbwa+TBrefine both. Not a
      # workaround: per TBbwa.pm, its own Bam/<id>_<lib>.bam is already
      # the deduplicated, un-refined bam (rmdup output renamed into
      # place, before TBrefine's separate GATK pass) - exactly what
      # GATK_Bam/<id>_<lib>.gatk.bam already is here, since GATK
      # refinement is precisely what this bypass skips. So the two are
      # byte-for-byte identical; symlinking rather than recomputing is
      # a faithful match, not a shortcut around a real difference.
      full_id = paste(batch_meta$ID[j], batch_meta$LibNumber[j], sep = "_")
      bam_path = file.path(bam_dir, paste0(full_id, ".bam"))
      if (!file.exists(bam_path))
        file.symlink(gatk_bam_path, bam_path)
      if (!file.exists(paste0(bam_path, ".bai")))
        file.symlink(paste0(gatk_bam_path, ".bai"), paste0(bam_path, ".bai"))
    }
  }
  
  # 13. Removing shortcuts of fastq files
  io_file_remove(file.path(project_dir, new_filenames))

  logger::log_info("\n")
  return(invisible())
}


