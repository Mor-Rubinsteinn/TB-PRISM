#' Run the TB-PRISM pipeline, or a chosen subset of its steps
#'
#' By default, executes the standard pipeline steps in order for a single
#' sequencing run: file import, FastQC, quality trimming, Kraken2 taxonomy,
#' MTBseq mapping and variant calling, resistance prediction, comparative
#' analysis, cluster detection, and report writing. Each step is idempotent
#' — already-completed work is detected and skipped.
#'
#' Which steps actually run is controlled by `steps`: pass one step name to
#' run just that step, several to run exactly those, or a group name from
#' [step_groups()] to run everything in that group - group names and step
#' names can be mixed freely. Steps always run in their fixed pipeline
#' order regardless of how you list them, since several depend on earlier
#' ones having already run. See [default_steps()] for the standard
#' sequence and [optional_steps()] for steps not included in it by default.
#'
#' @param input_files_list Character vector of paths to raw FASTQ files for
#'   this run. Can also be the path to a text file (one path per line)
#'   containing the FASTQ paths. Only used by the `new_seqrun` step.
#' @param project_dir Path to this sequencing run's project directory.
#'   Required if `steps` includes any of [default_steps()]; not used by the
#'   optional steps in [optional_steps()].
#' @param pipeline_dir Path to the root of the tbprism installation. Defaults
#'   to the `TB_PRISM_DIR` environment variable, falling back to
#'   [system.file()] within the installed package.
#' @param steps Character vector of step and/or group names to run.
#'   Defaults to [default_steps()] (the standard sequence).
#' @param sample_ids_file,output_dir Passed through to the `build_mst` step
#'   (see [step_build_mst()]); required if `steps` includes it.
#' @param sample_ids Passed through to the `remove_sample` step (see
#'   [step_remove_sample()]); required if `steps` includes it.
#' @param config_overrides Changes to the `dependencies/*.yml` settings for
#'   this run only; the YAML files themselves are not modified. A character
#'   vector of `"key.path=value"` pairs and/or paths to YAML files holding
#'   just the settings to change, or a nested list in the same shape as the
#'   loaded config. Key paths start with the config file name
#'   (`parameters.cutoffs.min_cover=30`, `resistance.LoF_grade=...`); the
#'   `parameters.` prefix may be left out. Later entries win over earlier
#'   ones. Only existing keys can be set, and policy settings are checked
#'   against their allowed values. Every override is logged, and the full
#'   configuration the run used is saved to `project_dir` as
#'   `TB-PRISM_config_<date>_<time>.yml`. The same overrides are available
#'   from the command line with `tbprism --set key=value` (see the README).
#'
#' @return Invisibly returns `NULL`.
#' @export
run_pipeline <- function(input_files_list = "input_files.txt",
                           project_dir = NULL,
                           pipeline_dir = Sys.getenv(
                           "TB_PRISM_DIR",
                           unset = system.file(package = "tbprism")),
                           steps = default_steps(),
                           sample_ids_file = NULL,
                           output_dir = NULL,
                           sample_ids = NULL,
                           config_overrides = NULL
                           ) {

  pipeline_dir = normalizePath(pipeline_dir)

  resolved_steps = resolve_steps(steps)

  config = load_config(pipeline_dir,
                       need_kraken_database = "read_taxonomy" %in% resolved_steps,
                       overrides = config_overrides)

  # Failing fast, before any setup or logging side effects, if a requested
  # step is missing the arguments it needs.
  needs_project_dir = any(resolved_steps %in% default_steps())
  if (needs_project_dir && is.null(project_dir))
    stop("project_dir is required for step(s): ",
        paste(intersect(resolved_steps, default_steps()), collapse = ", "))
  if ("build_mst" %in% resolved_steps && (is.null(sample_ids_file) || is.null(output_dir)))
    stop("Step 'build_mst' requires both sample_ids_file and output_dir.")
  if ("remove_sample" %in% resolved_steps && is.null(sample_ids))
    stop("Step 'remove_sample' requires sample_ids.")

  # A group-shared master_dir: let the group write everything this run
  # creates, whatever the umask of the session that runs it. Before
  # project_dir is created below, so that it is covered too.
  old_umask = io_group_shared_umask(config$dirs$master_dir)
  if (!is.null(old_umask)) on.exit(Sys.umask(old_umask), add = TRUE)

  if (!is.null(project_dir)) {
    # Always resolving to an absolute path, not just when project_dir is a
    # bare name - a relative path containing a slash (e.g. "out/myproj")
    # used to stay relative, which later steps that setwd() elsewhere
    # (cluster detection) would then resolve against the wrong directory.
    # project_dir commonly doesn't exist yet (new_seqrun is about to
    # create it), and normalizePath() can't resolve a non-existent path to
    # absolute at all (it just returns it unchanged, with a warning) -
    # fs::path_abs() does this correctly regardless of existence.
    project_dir = as.character(fs::path_abs(project_dir))
    config$dirs$this_project$project_dir = project_dir

    # MTBseq (via io_run_mtbseq()) and the resistance step's Snakemake run
    # (via io_run_snakemake()) both resolve their own working directory
    # from the external process's inherited cwd, not from project_dir - so
    # without this, they silently operate on whatever directory the R
    # session itself happened to be started in (confirmed by reproduction:
    # a fresh run launched from an unrelated directory created MTBseq's
    # entire GATK_Bam/Mpileup/.../log-file tree there instead of in
    # project_dir). project_dir may not exist yet here (new_seqrun is
    # about to create it) - io_create_dirs() is the same idempotent
    # "create if missing" call every step already uses for this, so this
    # doesn't fight with what new_seqrun does right after. Restored via
    # on.exit() so this function never leaves the caller's R session
    # sitting in a different directory than it started in.
    old_wd = getwd()
    on.exit(setwd(old_wd), add = TRUE)
    io_create_dirs(project_dir, NULL)
    setwd(project_dir)
  }

  # Sys.info()[["user"]], not system("whoami"): this needs to name the
  # exact same log file init_logging() below opens (which uses
  # Sys.info()[["user"]] itself) - two different detection methods here
  # risked disagreeing and silently targeting different files, besides the
  # unnecessary subprocess spawn on every run_pipeline() call.
  me = tryCatch(expr = Sys.info()[["user"]], error = function(e) NULL)

  f = io_list_input_files(paste0("TB-PRISM_", me, ".log"), patterns = "")
  if (length(f) ==1 && file.exists(f))
    io_write_tsv(df = data.frame(x = rep("", 2)), filename = f,
                 col.names = F, append = T)
  init_logging()
  log_title()
  log_config_overrides(config, project_dir = project_dir)

  if (length(input_files_list) == 1 && file.exists(input_files_list) &&
      !grepl("\\.(fq|fastq)(\\.gz)?$", input_files_list)) {
    input_files = scan(input_files_list, what = "", quiet = TRUE)
    if (!all(file.exists(input_files))) {
      for (f in input_files[!file.exists(input_files)])
        logger::log_warn(paste("No file", f))
    }
    input_files = input_files[file.exists(input_files)]
    
  } else {
    input_files = input_files_list
  }
    

  mtbseq_steps = io_read_table(
    file.path(pipeline_dir, "dependencies", "MTBseq_steps.tsv"))
  snakemakefile = file.path(pipeline_dir, "snakefiles", "Snakefile")
  draft_table = io_read_table(
    file.path(pipeline_dir, "dependencies", "draft_table.tsv"))

  # Every step as a no-argument thunk, so run_step() can be called
  # uniformly below regardless of each step's actual arguments. A thunk
  # only touches the variables it closes over when it's actually called,
  # so it's harmless for e.g. input_files to be unset here if "new_seqrun"
  # was never requested.
  registry = list(
    new_seqrun            = function() step_new_seqrun(input_files,
                                                        config,
                                                        project_dir = project_dir),
    fastqc                = function() step_fastqc(config,
                                                    project_dir = project_dir),
    quality_trim          = function() step_quality_trim(config,
                                                          project_dir = project_dir),
    read_taxonomy         = function() step_read_taxonomy(config,
                                                           project_dir = project_dir),
    map                   = function() step_map(config,
                                                mtbseq_steps = mtbseq_steps,
                                                project_dir = project_dir),
    mtbseq                = function() step_MTBseq(config,
                                                   mtbseq_steps = mtbseq_steps,
                                                   project_dir = project_dir),
    comparative_analysis  = function() step_add_2_comparative_analysis(config,
                                                                        draft_table = draft_table,
                                                                        pipeline_dir = pipeline_dir,
                                                                        project_dir = project_dir),
    cluster_detection     = function() step_find_clusters(config = config,
                                                           draft_table = draft_table,
                                                           mtbseq_steps = mtbseq_steps,
                                                           pipeline_dir = pipeline_dir,
                                                           project_dir = project_dir),
    resistance            = function() step_resistance(config,
                                                        snakemakefile,
                                                        pipeline_dir,
                                                        mtbseq_steps,
                                                        project_dir = project_dir),
    write_reports         = function() step_write_reports(config,
                                                           pipeline_dir = pipeline_dir,
                                                           project_dir = project_dir),
    delete_temp_dirs      = function() step_delete_temp_dirs(config,
                                             temp_dirs = c("snakemake_logs",
                                                           "Mpileup",
                                                           "Bam",
                                                           "Trimmed",
                                                           "GATK_Bam"),
                                             project_dir = project_dir),
    build_mst             = function() step_build_mst(config,
                                                       sample_ids_file = sample_ids_file,
                                                       output_dir = output_dir,
                                                       pipeline_dir = pipeline_dir),
    remove_sample         = function() step_remove_sample(config,
                                                           sample_ids = sample_ids)
  )

  display_names = step_display_names()
  for (s in resolved_steps)
    run_step(display_names[[s]], registry[[s]])

  invisible(NULL)
}

#' Load pipeline configuration
#'
#' Reads all YAML files from the `dependencies/` directory of the pipeline
#' installation and returns them as a single named list, where each element
#' corresponds to one YAML file (named without the `.yml` extension).
#'
#' Two machine-specific paths tracked in the YAML config can be overridden
#' with environment variables, so a fresh install doesn't require editing
#' tracked files: `TB_PRISM_MASTER_DIR` overrides `dirs.yml`'s `master_dir`,
#' and `TB_PRISM_KRAKEN_DB` overrides `parameters.yml`'s `kraken_db_path`.
#' This mirrors how [run_pipeline()]'s `pipeline_dir` argument is itself
#' overridable via `TB_PRISM_DIR`.
#'
#' If `master_dir` is still `dirs.yml`'s tracked placeholder (or points at a
#' directory that doesn't exist) and `TB_PRISM_MASTER_DIR` isn't set, an
#' interactive session is prompted once for a real path; the same happens
#' for `kraken_db_path` if it's still `parameters.yml`'s placeholder or
#' doesn't point at a real, already-built Kraken2 database and
#' `TB_PRISM_KRAKEN_DB` isn't set. Either answer is saved to `~/.Renviron` so
#' future sessions pick it up automatically. A non-interactive session
#' (Docker, CI, a batch job) has nobody to ask, so it aborts instead with a
#' message naming the relevant environment variable as what to set.
#'
#' @param pipeline_dir Path to the pipeline root directory. Defaults to the
#'   installed package location.
#' @param need_kraken_database If `FALSE`, `kraken_db_path` is not resolved
#'   (nothing is looked up or asked for, and `TB_PRISM_KRAKEN_DB` is ignored),
#'   for runs that don't include the `read_taxonomy` step. Defaults to `TRUE`.
#' @param overrides Per-run changes to the YAML settings; see
#'   `config_overrides` in [run_pipeline()]. An override of `dirs.master_dir`
#'   or `parameters.kraken_db_path` takes precedence over the
#'   `TB_PRISM_MASTER_DIR`/`TB_PRISM_KRAKEN_DB` environment variables.
#'
#' @return A named list of configuration values.
#' @export
load_config <- function(pipeline_dir = system.file(package = "tbprism"),
                        need_kraken_database = TRUE,
                        overrides = NULL) {
  config = read_config_files(pipeline_dir)
  config = apply_config_overrides(config, overrides)

  # Precedence, lowest to highest: the YAML files, the environment
  # variables, then an explicit per-run override. An explicit override is
  # only checked, never prompted about or saved to ~/.Renviron: it was
  # given for this run, and a wrong one should stop the run.
  master_dir_override = Sys.getenv("TB_PRISM_MASTER_DIR", unset = NA)
  if (config_overridden(config, "dirs.master_dir")) {
    if (!dir.exists(config$dirs$master_dir))
      log_abort(step_name = "Configuration", msg = paste(
        "master_dir given as an override does not exist:", config$dirs$master_dir))
  }
  else if (!is.na(master_dir_override)) {
    # Checked here, not left to the first step that writes there: an
    # unchecked one surfaced only later, as warnings such as
    # 'path[1]="/path/to/test_master_dir/Resistance": No such file or directory'.
    if (!dir.exists(master_dir_override))
      log_abort(step_name = "Configuration", msg = paste0(
        "TB_PRISM_MASTER_DIR is set to ", master_dir_override, ", which does ",
        "not exist. Create it (mkdir -p ", master_dir_override, ") or point ",
        "TB_PRISM_MASTER_DIR at your existing master_dir."))
    config$dirs$master_dir = master_dir_override
  }
  else
    config$dirs$master_dir = resolve_master_dir(config$dirs$master_dir)
  
  # With read_taxonomy_policy: skip, the read_taxonomy step doesn't run
  # Kraken2, so no database is needed (nor asked for).
  if (need_kraken_database && !kraken_skipped(config)) {
    kraken_db_override = Sys.getenv("TB_PRISM_KRAKEN_DB", unset = NA)
    if (config_overridden(config, "parameters.kraken_db_path")) {
      if (!file.exists(file.path(config$parameters$kraken_db_path, "hash.k2d")))
        log_abort(step_name = "Configuration", msg = paste(
          "kraken_db_path given as an override is not a Kraken2 database",
          "(no hash.k2d):", config$parameters$kraken_db_path))
    }
    else if (!is.na(kraken_db_override))
      config$parameters$kraken_db_path = kraken_db_override
    else
      config$parameters$kraken_db_path = resolve_kraken_db_path(config$parameters$kraken_db_path)
  }

  config
}

# Shared by resolve_master_dir() and resolve_kraken_db_path(): the first
# time load_config() finds a config path still at its tracked placeholder
# (or otherwise invalid, per `valid`) with no override env var already set,
# prompts for a real one interactively and persists it to ~/.Renviron (as
# `<env_var>=<path>`) so future sessions pick it up automatically without
# asking again - rather than requiring the user to find and edit a tracked
# YAML file or export an environment variable themselves before anything
# works. Also sets the env var for the current session via Sys.setenv(), so
# it takes effect immediately without needing a restart.
#
# ask_user() can genuinely ask over stdin even when interactive() is FALSE
# (e.g. `docker run -i`) - see ask_user.R - so this always tries asking
# rather than assuming a non-interactive session means nobody's there. If
# nobody actually answers (a Docker/CI/cron run with no stdin, or `-i` used
# unattended), this fails loudly with a message naming `env_var`
# specifically - caught here rather than left to ask_user()'s own generic
# "set the relevant policy parameter in parameters.yml" message, which
# doesn't name the actual variable to set - rather than silently proceeding
# with a placeholder/invalid path that would only surface as a confusing
# error much later, the first time some step actually tries to use it.
#
# `create_if_missing`: master_dir is just a directory the pipeline writes
# into, so an interactive session can be offered to create it on the spot.
# kraken_db_path can't be "created" the same way - it has to already be a
# real, pre-built Kraken2 database - so that offer is skipped for it, and
# `valid` (checked again after the prompt) is what catches a path that
# still isn't a real database.
resolve_config_path = function(value, placeholder, env_var, prompt_msg,
                               valid = dir.exists, create_if_missing = FALSE) {
  needs_setup = identical(value, placeholder) || !valid(value)
  if (!needs_setup) return(value)

  path = tryCatch(
    ask_user(prompt_msg, step = "Configuration"),
    tbprism_ask_user_no_answer = function(e) {
      log_abort(step_name = "Configuration", msg = paste0(
        env_var, " is not configured (its tracked default is still a ",
        "placeholder, or doesn't point at something valid), and nobody ",
        "answered when asked for a value. Set the ", env_var,
        " environment variable before running non-interactively (Docker, ",
        "CI, a batch job)."))
    })
  path = path.expand(path)

  if (create_if_missing && !dir.exists(path)) {
    create = ask_user(paste(path, "does not exist yet. Create it?"),
                      options = c("Yes", "No"), step = "Configuration")
    if (identical(create, "No"))
      log_abort(step_name = "Configuration", msg = paste(env_var, "setup cancelled."))
    dir.create(path, recursive = TRUE)
  }

  if (!valid(path))
    log_abort(step_name = "Configuration",
             msg = paste(path, "does not look valid for", env_var))

  renviron = path.expand("~/.Renviron")
  cat(paste0("\n", env_var, "=", path, "\n"), file = renviron, append = TRUE)
  env_arg = list(path)
  names(env_arg) = env_var
  do.call(Sys.setenv, env_arg)
  logger::log_info(paste0(
    "Saved ", env_var, "=", path, " to ", renviron,
    " - future sessions will use it automatically."))

  path
}

#' @noRd
resolve_master_dir = function(master_dir) {
  resolve_config_path(
    master_dir, placeholder = "/path/to/master_dir",
    env_var = "TB_PRISM_MASTER_DIR",
    prompt_msg = paste0(
      "TB-PRISM needs a master_dir: the root of your persistent, ",
      "cross-run data store (reference genome, resistance catalogs, the ",
      "comparative-analysis sample pool, and the cumulative archive of ",
      "every report ever produced). This directory is shared and grows ",
      "indefinitely across every pipeline run - it is not per-project.\n\n",
      "You're only asked this once; the answer is saved to ~/.Renviron.\n\n",
      "Enter a path for master_dir:"),
    valid = dir.exists, create_if_missing = TRUE)
}

# hash.k2d is the core Kraken2 database file (always present in a real,
# built database) - checking for it specifically catches an empty/wrong
# directory that dir.exists() alone would happily accept.
#' @noRd
resolve_kraken_db_path = function(kraken_db_path) {
  resolve_config_path(
    kraken_db_path, placeholder = "/path/to/kraken2_db",
    env_var = "TB_PRISM_KRAKEN_DB",
    prompt_msg = paste0(
      "TB-PRISM needs a Kraken2 database: a directory already built with ",
      "`kraken2-build` (or downloaded pre-built, e.g. from ",
      "https://benlangmead.github.io/aws-indexes/k2), covering at least ",
      "genus Mycobacterium.\n\n",
      "You're only asked this once; the answer is saved to ~/.Renviron.\n\n",
      "Enter the path to your Kraken2 database:"),
    valid = function(path) file.exists(file.path(path, "hash.k2d")),
    create_if_missing = FALSE)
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
