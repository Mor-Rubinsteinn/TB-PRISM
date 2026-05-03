#' Run the full TB-PRISM pipeline
#'
#' Executes all pipeline steps in order for a single sequencing run: file
#' import, FastQC, quality trimming, Kraken2 taxonomy, MTBseq mapping and
#' variant calling, resistance prediction, comparative analysis, cluster
#' detection, and report writing. Each step is idempotent — already-completed
#' work is detected and skipped.
#'
#' @param input_files Character vector of paths to raw FASTQ files for this
#'   run. Can also be the path to a text file (one path per line) containing
#'   the FASTQ paths.
#' @param pipeline_dir Path to the root of the tbprism installation. Defaults
#'   to the `TB_PRISM_DIR` environment variable, falling back to
#'   [system.file()] within the installed package.
#' @param run_ca Logical passed to [step_MTBseq()]. Set `FALSE` to skip
#'   MTBseq comparative analysis (useful when adding samples incrementally).
#'
#' @return Invisibly returns `NULL`.
#' @export
run_pipeline <- function(input_files,
                         pipeline_dir = Sys.getenv(
                           "TB_PRISM_DIR",
                           unset = system.file(package = "tbprism")),
                         run_ca = FALSE) {

  pipeline_dir = normalizePath(pipeline_dir)

  config = load_config(pipeline_dir)

  if (length(input_files) == 1 && file.exists(input_files) &&
      !grepl("\\.(fq|fastq)(\\.gz)?$", input_files)) {
    input_files = scan(input_files, what = "", quiet = TRUE)
  }

  mtbseq_steps = io_read_table(
    file.path(pipeline_dir, "dependencies", "MTBseq_steps.tsv"))
  snakemakefile = file.path(pipeline_dir, "snakefiles", "Snakefile")
  draft_table = io_read_table(
    file.path(pipeline_dir, "dependencies", "draft_table.tsv"))

  run_step("New sequencing run",       function() step_new_seqrun(input_files, config))
  run_step("FastQC",                   function() step_fastqc(config))
  run_step("Quality trimming",         function() step_quality_trim(config))
  run_step("Read taxonomy",            function() step_read_taxonomy(config))
  run_step("MTBseq",                   function() step_MTBseq(config, mtbseq_steps = mtbseq_steps, run_ca = run_ca))
  run_step("Resistance",               function() step_resistance(config, snakemakefile))
  run_step("Comparative analysis",     function() step_add_2_comparative_analysis(config))
  run_step("Cluster detection",        function() step_find_clusters(config = config,
                                                                     draft_table = draft_table,
                                                                     mtbseq_steps = mtbseq_steps))
  run_step("Write reports",            function() step_write_reports(config, pipeline_dir = pipeline_dir))

  invisible(NULL)
}

#' Load pipeline configuration
#'
#' Reads all YAML files from the `dependencies/` directory of the pipeline
#' installation and returns them as a single named list, where each element
#' corresponds to one YAML file (named without the `.yml` extension).
#'
#' @param pipeline_dir Path to the pipeline root directory. Defaults to the
#'   installed package location.
#'
#' @return A named list of configuration values.
#' @export
load_config <- function(pipeline_dir = system.file(package = "tbprism")) {
  configdir = file.path(pipeline_dir, "dependencies")
  configfiles = list.files(configdir, pattern = "\\.yml$", full.names = TRUE)
  if (length(configfiles) == 0)
    stop("No YAML config files found in ", configdir)
  config = lapply(configfiles, yaml::read_yaml)
  names(config) = sub("\\.yml$", "", basename(configfiles))
  config
}

#' @importFrom utils capture.output read.delim read.table sessionInfo write.table
NULL

# Suppress R CMD check notes for dplyr NSE column names and for internal
# functions that are resolved at runtime.
utils::globalVariables(c(
  "Nreads", "Scientific_Name", "all_kraken", "d", "desc", "drug",
  "id", "msg", "percentage", "piplinetitle", "prev_dir_id", "snakemake"
))

# empty_res_region: default value used in get_drug_conf() default argument
empty_res_region <- data.frame(
  GeneID = character(), GeneName = character(),
  From = integer(), To = integer(),
  stringsAsFactors = FALSE
)
