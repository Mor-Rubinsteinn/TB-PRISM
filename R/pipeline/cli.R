# The command-line interface behind bin/tbprism: parses the command-line
# arguments and calls run_pipeline(), so a run (including per-run changes
# to the dependencies/*.yml settings) can be started from a shell without
# writing R code. Kept in the package rather than in the script itself so
# the argument handling can be tested.

cli_usage = function() {
  paste(
    "Usage: tbprism [options]",
    "",
    "Run the TB-PRISM pipeline for one sequencing run.",
    "",
    "Run options:",
    "  -p, --project-dir DIR      This sequencing run's project directory",
    "                             (required for the standard steps).",
    "  -i, --input-files FILE     Text file listing the raw FASTQ files (one per",
    "                             line), or FASTQ files themselves; repeat or",
    "                             separate with commas. Default: input_files.txt",
    "  -s, --steps STEPS          Comma-separated steps and/or step groups to run.",
    "                             Default: the standard sequence (see --list-steps).",
    "      --sample-ids-file FILE For the build_mst step.",
    "      --output-dir DIR       For the build_mst step.",
    "      --sample-ids IDS       Comma-separated sample IDs, for remove_sample.",
    "      --pipeline-dir DIR     The TB-PRISM installation. Default: $TB_PRISM_DIR,",
    "                             else the installed package.",
    "",
    "Changing settings for this run (dependencies/*.yml is not modified):",
    "      --set KEY=VALUE        Change one setting. KEY is a dotted path starting",
    "                             with the config file name; 'parameters.' may be",
    "                             left out. Repeat for several settings, e.g.",
    "                               --set cutoffs.min_cover=30",
    "                               --set mtb_include_policy=takeall",
    "                               --set trim_param.MINLEN=36",
    "                               --set resistance.LoF_grade=...",
    "                             Lists: --set top_taxa.taxonnames=genus,species",
    "                             Unset a value: --set mst_runtime_warning_minutes=null",
    "  -c, --config FILE          YAML file with the settings to change, in the same",
    "                             layout as the dependencies/*.yml files. Can be",
    "                             repeated and mixed with --set; later ones win.",
    "      --show-config [KEY]    Print the settings this run would use (after",
    "                             --config/--set), or just the section KEY, and exit.",
    "",
    "Other:",
    "      --list-steps           Print the available steps and step groups, and exit.",
    "  -h, --help                 Print this help, and exit.",
    "",
    "Every change is written to the run's log, and the full set of settings a run",
    "used is saved in the project directory as TB-PRISM_config_<date>_<time>.yml.",
    sep = "\n")
}

# Splits the argument vector into a named list of options. Options that
# may be repeated collect into vectors; `overrides` keeps --set and
# --config together in command-line order, so later ones win.
cli_parse_args = function(args) {
  value_opts = c("-p" = "project_dir", "--project-dir" = "project_dir",
                 "-i" = "input_files", "--input-files" = "input_files",
                 "-s" = "steps", "--steps" = "steps",
                 "--sample-ids-file" = "sample_ids_file",
                 "--output-dir" = "output_dir",
                 "--sample-ids" = "sample_ids",
                 "--pipeline-dir" = "pipeline_dir",
                 "--set" = "set", "-c" = "config", "--config" = "config")
  flag_opts = c("-h" = "help", "--help" = "help",
                "--list-steps" = "list_steps")
  repeatable = c("input_files", "steps", "sample_ids")

  out = list(overrides = character(0))
  i = 1
  while (i <= length(args)) {
    a = args[i]
    val = NULL
    if (grepl("^--[^=]+=", a)) {
      val = sub("^--[^=]+=", "", a)
      a = sub("=.*$", "", a)
    }

    if (a %in% names(flag_opts)) {
      out[[flag_opts[[a]]]] = TRUE
    } else if (a == "--show-config") {
      out$show_config = TRUE
      if (!is.null(val)) {
        out$show_config_key = val
      } else if (i < length(args) && !startsWith(args[i + 1], "-")) {
        i = i + 1
        out$show_config_key = args[i]
      }
    } else if (a %in% names(value_opts)) {
      if (is.null(val)) {
        if (i == length(args))
          stop("Option ", a, " needs a value.", call. = FALSE)
        i = i + 1
        val = args[i]
      }
      name = value_opts[[a]]
      if (name == "set") {
        if (!grepl("=", val, fixed = TRUE))
          stop("--set expects KEY=VALUE, got '", val, "'.", call. = FALSE)
        out$overrides = c(out$overrides, val)
      } else if (name == "config") {
        if (!file.exists(val))
          stop("Config file not found: ", val, call. = FALSE)
        out$overrides = c(out$overrides, normalizePath(val))
      } else if (name %in% repeatable) {
        out[[name]] = c(out[[name]], trimws(strsplit(val, ",", fixed = TRUE)[[1]]))
      } else {
        out[[name]] = val
      }
    } else {
      stop("Unknown argument '", args[i], "'. See tbprism --help.", call. = FALSE)
    }
    i = i + 1
  }
  out
}

cli_pipeline_dir = function(opts) {
  if (!is.null(opts$pipeline_dir)) return(opts$pipeline_dir)
  Sys.getenv("TB_PRISM_DIR", unset = system.file(package = "tbprism"))
}

# Entry point for bin/tbprism. Returns the exit status rather than calling
# quit() itself, so it can be tested.
cli_main = function(args = commandArgs(trailingOnly = TRUE)) {
  status = tryCatch({
    opts = cli_parse_args(args)

    if (isTRUE(opts$help) || length(args) == 0) {
      cat(cli_usage(), "\n")
      return(0L)
    }

    if (isTRUE(opts$list_steps)) {
      cat("Standard steps (run in this order):\n ",
          paste(default_steps(), collapse = "\n  "), "\n")
      cat("Optional steps:\n ", paste(optional_steps(), collapse = "\n  "), "\n")
      groups = step_groups()
      cat("Step groups:\n")
      for (g in names(groups))
        cat("  ", g, ": ", paste(groups[[g]], collapse = ", "), "\n", sep = "")
      return(0L)
    }

    if (isTRUE(opts$show_config)) {
      config = read_config_files(normalizePath(cli_pipeline_dir(opts)))
      config = apply_config_overrides(config, opts$overrides)
      attr(config, "overrides") = NULL
      if (!is.null(opts$show_config_key)) {
        path = resolve_override_path(
          strsplit(opts$show_config_key, ".", fixed = TRUE)[[1]], config)
        shown = list(get_config_value(config, path))
        names(shown) = paste(path, collapse = ".")
        config = shown
      }
      cat(yaml::as.yaml(config))
      return(0L)
    }

    # Paths typed on the command line are relative to where the command was
    # run. run_pipeline() setwd()s into project_dir before it reads the
    # input files, so a relative path would otherwise be looked up there.
    abs_path = function(p) if (is.null(p)) NULL else as.character(fs::path_abs(p))
    if (!is.null(opts$input_files))
      opts$input_files = vapply(opts$input_files, abs_path, character(1),
                                USE.NAMES = FALSE)

    run_args = list(pipeline_dir = cli_pipeline_dir(opts),
                    project_dir = opts$project_dir,
                    sample_ids_file = abs_path(opts$sample_ids_file),
                    output_dir = abs_path(opts$output_dir),
                    sample_ids = opts$sample_ids,
                    config_overrides = if (length(opts$overrides) > 0) opts$overrides)
    if (!is.null(opts$input_files)) run_args$input_files_list = opts$input_files
    if (!is.null(opts$steps)) run_args$steps = opts$steps
    run_args = run_args[!vapply(run_args, is.null, logical(1))]

    do.call(run_pipeline, run_args)
    0L
  }, error = function(e) {
    msg = conditionMessage(e)
    if (nzchar(msg)) message("tbprism: ", msg)
    1L
  })
  status
}
