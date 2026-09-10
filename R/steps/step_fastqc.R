#' Run FastQC and MultiQC quality control
#'
#' Runs FastQC on all FASTQ files in the project's `Fastqfiles` directory,
#' skipping samples that already have results. Aggregates output with MultiQC.
#' Samples already processed in a previous run are detected automatically and
#' not reprocessed.
#'
#' @param config Named list of pipeline configuration loaded from the YAML
#'   files in `inst/dependencies/` (see [load_config()]).
#' @param project_dir Path to this sequencing run's project directory.
#'
#' @return Invisibly returns the path to the FastQC output directory.
#' @export
step_fastqc <- function(config, project_dir) {
  
  step_name = "Step: Fastqc quality control"

  # 1. Validate inputs
  input_files <- io_list_input_files(
    file.path(project_dir,
              config$dirs$this_project$fastqfiles_dir),
    patterns = config$filename_patterns$fastq_patterns, 
    step_name = step_name)

  # 2. Create results directory
  fastqc_dir = file.path(project_dir,
                         config$dirs$this_project$fastqc_dir)
  io_create_dirs(fastqc_dir, NULL)

  # 3. Read metadata
  metadatafile = file.path(project_dir,
                           config$filenames$metadata)
  metadata = read.delim(metadatafile, stringsAsFactors = F, check.names = F)
  input_files = input_files[input_files %in% c(metadata$R1_raw_file, metadata$R2_raw_file)]

  # 4. Find sample IDs for which the analysis was already run.
  # We don't need to run it again
  preexist_html = io_check_preexist(dir = fastqc_dir,
                                    sampleids = metadata$ID,
                                    filename_pattern = config$filename_patterns$fastqc$html,
                                    n = 2)
  preexist_zip = io_check_preexist(dir = fastqc_dir,
                                   sampleids = metadata$ID,
                                   filename_pattern = config$filename_patterns$fastqc$zip,
                                   n = 2)
  preexist = intersect(preexist_html, preexist_zip)
  if (length(preexist) > 0) {
    logger::log_info(paste(paste("\nAlready have Fastqc files for",preexist), collapse = ""))
    logger::log_info("\n")
  }

  metadata1 = metadata[!metadata$ID %in% preexist,]
  if (nrow(metadata1) >0) {

    # 5. number of cores to use
    n_cores = get_n_cores(config$parameters$nc)

    # 6. run fastqc on unprocessed samples only. Every fastq filename
    # pattern starts with "<ID>_" (see filename_patterns.yml), so anchoring
    # each ID to the start of the basename plus a trailing "_" is what
    # stops e.g. sample "S1" from also matching sample "S10"'s files.
    id_pattern = paste0("^(", paste(metadata1$ID, collapse = "|"), ")_")
    input_files1 = input_files[grepl(id_pattern, basename(input_files))]
    io_run_fastqc(input_files1, fastqc_dir, n_cores, step_name=step_name)

  }


  # 7. run multiqc

  # Checking if we already ran multiqc
  multiqc_dirs = io_list_input_files(fastqc_dir,
                                    patterns = config$filename_patterns$multiqc_dir,
                                    step_name = step_name)
  statfile = lapply(multiqc_dirs, io_list_input_files,
                    patterns = config$filenames$multiqc_stat,
                    step_name = step_name)
  statfile = unlist(statfile)
  if (length(statfile) > 0)
    statfile = statfile[file.exists(statfile)]
  
  final_multiqc_dir <- file.path(fastqc_dir,
                         config$dirs$this_project$multiqc_dir)
  
  while (length(statfile) >0) {
    f = statfile[1]
    multiqc_dir = dirname(f)
    html_file = sub("_data$", "_report.html", multiqc_dir)
    qc_stat = io_read_table(f)
    # Making sure all samples appear in the statistics file. qc_stat$Sample
    # is the full filename stem (e.g. "22TBS0511_S9_R1") without its
    # extension, so anchoring the match to the start of the basename plus
    # the extension's leading "." stops e.g. stem "S1_L1_R1" from also
    # matching a different file "S1_L1_R10.fq.gz".
    ind = lapply(qc_stat$Sample, function(x)
      grep(paste0("^", x, "\\."), basename(input_files)))
    ind = unlist(ind)
    if (all(sort(ind) == seq_len(length(input_files)))) {
        if (multiqc_dir != final_multiqc_dir) {
        io_copy(multiqc_dir, final_multiqc_dir)
        new_multiqc_file <- final_multiqc_dir |>
          stringr::str_replace("_data$", "_report.html")
        old_multiqc_file <- multiqc_dir |>
          stringr::str_replace("_data_", "_report_") |>
          stringr::str_c(".html")
        io_copy(old_multiqc_file, new_multiqc_file)
      }
      logger::log_info("\n")
      return(invisible())
    } else {
      if (multiqc_dir == final_multiqc_dir) {
        # new_html_file is grown in lockstep with new_dirname (both re-derived
        # from their own previous value each iteration, not from the
        # original multiqc_dir/html_file), and the loop also checks
        # file.exists(new_html_file) - not just dir.exists(new_dirname) - so
        # a second stale directory needing "_a_a" gets a matching
        # "..._a_a.html", instead of both collisions landing on the same
        # "..._a.html" and silently overwriting the first rename.
        new_dirname = multiqc_dir
        new_html_file = html_file
        while (dir.exists(new_dirname) || file.exists(new_html_file)) {
          new_dirname = paste(new_dirname, "a", sep = "_")
          new_html_file = sub("\\.html$", "_a.html", new_html_file)
        }
        io_rename(multiqc_dir, new_dirname)
        io_rename(html_file, new_html_file)
      }
    }
    statfile = statfile[-1]
  }
  
  io_run_multiqc(dir = fastqc_dir, env = config$conda_env$multiqc, step_name = step_name)
  logger::log_info("\n")

  invisible(fastqc_dir)
}
