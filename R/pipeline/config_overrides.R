# Per-run overrides of the values in dependencies/*.yml, so a user can
# change a cutoff or a policy for one run (from the command line, from a
# small YAML file, or from R) without editing the tracked YAML files that
# every other run also reads.
#
# Overrides are addressed by a dotted key path whose first part is the
# config file the value lives in, e.g. `parameters.cutoffs.min_cover` or
# `resistance.LoF_grade`. Since nearly everything a user would want to
# change is in parameters.yml, the `parameters.` prefix can be left out
# (`cutoffs.min_cover`): a path whose first part isn't a config file name is
# looked up in parameters.yml.
#
# Only keys that already exist in the YAML files can be overridden. That is
# deliberate: a typo (`cutoffs.min_cover` spelled `cutoffs.mincover`) would
# otherwise be silently added as a new key that no step ever reads, and the
# run would go ahead with the value the user thought they had changed.

# Allowed values for the settings that are a choice between named
# behaviours. Each list mirrors the switch() that reads the setting (named
# here in a comment), so an override with a misspelled policy fails up
# front instead of partway through a run.
config_allowed_values = function() {
  list(
    # update_all_kraken(), ids_4_resistance_update()
    "parameters.update_policy.kraken"       = c("skip", "replace", "quit", "ask_user"),
    "parameters.update_policy.resistance"   = c("skip", "replace", "quit", "ask_user"),
    # already_in_ca_decide()
    "parameters.already_in_ca"              = c("skip", "replace", "ask_user"),
    # step_map(), filter_by_cover()
    "parameters.mtb_include_policy"         = c("skip", "takeall", "quit", "ask_user"),
    "parameters.comparative_analysis_include_policy" =
                                              c("skip", "takeall", "quit", "ask_user"),
    # step_delete_temp_dirs()
    "parameters.delete_temp_dirs_policy"    = c("ask_user", "auto_confirm", "skip"),
    "parameters.keep_NTM_trimmed"           = c("TRUE", "FALSE", "ask_user"),
    # step_quality_trim(), step_read_taxonomy()
    "parameters.quality_trim_policy"        = c("run", "skip"),
    "parameters.read_taxonomy_policy"       = c("run", "skip"),
    # get_seqdate(), get_seqplatform(), get_seqrun()
    "parameters.seqdate"                    = c("skip", "seqfile_date", "ask_user"),
    "parameters.seqplatform"                = c("skip", "ask_user"),
    "parameters.seqrun"                     = c("skip", "origdirname", "ask_user"),
    # step_read_taxonomy(): memory_map copies the database into RAM; any
    # other value reads it from disk
    "parameters.kraken_db_load"             = c("memory_map", "disk"),
    # io_import_files()
    "parameters.import_mode"                = c("symlink", "copy"),
    # drug_res_4_report()
    "parameters.report_res_mutations.first_line_mutations" =
      c("status", "high", "high_unknown", "no_synonymous", "all"),
    "parameters.report_res_mutations.second_line_mutations" =
      c("status", "high", "high_unknown", "no_synonymous", "all"),
    "parameters.report_res_mutations.report_2line" = c("no", "high_1line", "yes")
  )
}

# Settings that decide what gets written into master_dir's cross-run data
# (the comparative-analysis pool, the cumulative kraken/resistance tables,
# the catalogs). Changing one of these for a single run mixes results
# produced under different rules in that shared data, so an override of
# any of them is logged as a warning rather than just as information.
config_shared_state_prefixes = function() {
  c("parameters.cutoffs", "parameters.trim_param", "parameters.top_taxa",
    "parameters.is_BCG", "parameters.update_policy",
    "parameters.already_in_ca", "parameters.mtb_include_policy",
    "parameters.comparative_analysis_include_policy",
    "parameters.quality_trim_policy", "parameters.read_taxonomy_policy",
    "dirs", "filenames", "filename_patterns", "resistance", "drugs")
}

# Reads every YAML file in <pipeline_dir>/dependencies into one named list,
# one element per file (named without the extension). This is the plain
# read with nothing resolved or overridden - load_config() builds on it.
read_config_files = function(pipeline_dir) {
  configdir = file.path(pipeline_dir, "dependencies")
  configfiles = list.files(configdir, pattern = "\\.ya?ml$", full.names = TRUE)
  if (length(configfiles) == 0)
    stop("No YAML config files found in ", configdir)
  config = lapply(configfiles, yaml::read_yaml)
  names(config) = sub("\\.ya?ml$", "", basename(configfiles))
  config
}

# Turns whatever form the overrides were given in into a list of
# list(path = <character vector of key parts>, value = <value>), checked
# against `config` (the defaults) and with command-line strings converted
# to the type of the value they replace.
#
# `overrides` can be any mix of:
#   - "key.path=value" strings (what the command line passes),
#   - paths to YAML files holding a partial copy of the config, e.g.
#       parameters:
#         cutoffs:
#           min_cover: 30
#     (the top level may also be parameters.yml's own keys directly), and
#   - a nested R list in that same shape.
normalize_config_overrides = function(overrides, config) {
  if (is.null(overrides) || length(overrides) == 0) return(list())

  if (is.character(overrides)) {
    entries = lapply(overrides, function(x) {
      if (grepl("=", x, fixed = TRUE)) {
        parse_override_string(x, config)
      } else if (file.exists(x)) {
        flatten_override_list(yaml::read_yaml(x), config, source = x)
      } else {
        stop("Config override '", x, "' is neither a key=value pair nor an ",
             "existing YAML file.", call. = FALSE)
      }
    })
    # key=value strings each give one entry, files give a list of entries
    entries = unlist(lapply(entries, function(e)
      if (!is.null(e$path)) list(e) else e), recursive = FALSE)
    return(entries)
  }

  if (is.list(overrides))
    return(flatten_override_list(overrides, config, source = "config_overrides"))

  stop("config_overrides must be a character vector (key=value pairs and/or ",
       "YAML file paths) or a nested list.", call. = FALSE)
}

# One "key.path=value" string -> one override entry.
parse_override_string = function(x, config) {
  key = trimws(sub("=.*$", "", x))
  raw = trimws(sub("^[^=]*=", "", x))
  if (key == "")
    stop("Config override '", x, "' has no key before '='.", call. = FALSE)
  path = resolve_override_path(strsplit(key, ".", fixed = TRUE)[[1]], config)
  default = get_config_value(config, path)
  value = coerce_override_value(raw, default, key = paste(path, collapse = "."))
  check_override_value(path, value)
  list(path = path, value = value)
}

# A nested list (from R or from a YAML file) -> override entries, one per
# leaf. Recursion follows the shape of the defaults: it only descends into
# a list where the default at that point is itself a named list, so a value
# that is legitimately a list or vector (e.g. top_taxa.taxonnames) is taken
# whole rather than being split up.
flatten_override_list = function(x, config, source) {
  if (length(x) == 0) return(list())
  if (is.null(names(x)) || any(names(x) == ""))
    stop("Config overrides from ", source, " must be a named list/mapping.",
         call. = FALSE)

  # The top level may be either config file names (parameters:, dirs:, ...)
  # or parameters.yml's own keys directly.
  out = list()
  walk = function(node, prefix) {
    for (nm in names(node)) {
      path = c(prefix, nm)
      if (length(prefix) == 0) path = resolve_override_path(nm, config)
      else resolve_override_path(path, config)  # validates the key exists
      default = get_config_value(config, path)
      if (is.list(node[[nm]]) && !is.null(names(node[[nm]])) &&
          is.list(default) && !is.null(names(default))) {
        walk(node[[nm]], path)
      } else {
        value = node[[nm]]
        if (is.list(default) && !is.null(names(default)))
          stop_override_section(paste(path, collapse = "."), default)
        check_override_value(path, value)
        out[[length(out) + 1]] <<- list(path = path, value = value)
      }
    }
  }
  walk(x, character(0))
  out
}

# Adds the implicit "parameters" prefix if needed, and checks that every
# part of the path names an existing key, with an error that lists what is
# available at the level where the path went wrong.
resolve_override_path = function(path, config) {
  if (!path[1] %in% names(config)) path = c("parameters", path)
  node = config
  for (i in seq_along(path)) {
    if (!is.list(node) || is.null(names(node)) || !path[i] %in% names(node)) {
      here = paste(path[seq_len(i - 1)], collapse = ".")
      available = if (is.list(node) && !is.null(names(node))) names(node) else character(0)
      msg = paste0("Unknown config key '", paste(path, collapse = "."), "'")
      if (length(available) > 0)
        msg = paste0(msg, ": '", here, "' has no key '", path[i],
                     "'. Available keys there: ",
                     paste(available, collapse = ", "))
      else
        msg = paste0(msg, ": '", here, "' is a single value, not a section.")
      stop(msg, call. = FALSE)
    }
    node = node[[path[i]]]
  }
  path
}

get_config_value = function(config, path) {
  node = config
  for (p in path) node = node[[p]]
  node
}

set_config_value = function(config, path, value) {
  if (length(path) == 1) {
    # x[name] = list(NULL) keeps the key with a null value, where
    # x[[name]] = NULL would delete it.
    config[path] = list(value)
    return(config)
  }
  config[[path[1]]] = set_config_value(config[[path[1]]], path[-1], value)
  config
}

# Converts a command-line string to the type of the default it replaces.
# Values are parsed as YAML (so `30`, `1.5e+08`, `TRUE`, `null` and
# `[genus, species]` mean what they would in the YAML files), except that a
# setting whose default is text stays text unless the value is a number:
# YAML would otherwise turn e.g. report_2line=yes into TRUE. A list/vector
# setting also accepts a plain comma-separated value (`a,b,c`).
coerce_override_value = function(raw, default, key) {
  if (is.list(default) && !is.null(names(default)))
    stop_override_section(key, default)

  parsed = tryCatch(yaml::yaml.load(raw), error = function(e) raw)

  if (raw %in% c("null", "~", "NULL")) return(NULL)

  if (length(default) > 1 && !grepl("^\\[", raw)) {
    parts = trimws(strsplit(raw, ",", fixed = TRUE)[[1]])
    parsed = lapply(parts, function(p) tryCatch(yaml::yaml.load(p), error = function(e) p))
    parsed = if (is.character(default)) parts else unlist(parsed)
    return(parsed)
  }

  if (is.character(default)) {
    if (is.numeric(parsed) && length(parsed) == 1) return(parsed)
    return(raw)
  }

  if (is.numeric(default)) {
    if (is.numeric(parsed)) return(parsed)
    n = suppressWarnings(as.numeric(raw))
    if (is.na(n))
      stop("Config key '", key, "' expects a number, got '", raw, "'.",
           call. = FALSE)
    return(n)
  }

  parsed
}

stop_override_section = function(key, default) {
  stop("Config key '", key, "' is a section, not a single value - set one ",
       "of its keys instead: ", paste(names(default), collapse = ", "),
       call. = FALSE)
}

check_override_value = function(path, value) {
  key = paste(path, collapse = ".")
  allowed = config_allowed_values()[[key]]
  if (is.null(allowed)) return(invisible(TRUE))
  if (length(value) != 1 || !as.character(value) %in% allowed)
    stop("Invalid value '", paste(value, collapse = ","), "' for config key '",
         key, "'. Allowed values: ", paste(allowed, collapse = ", "),
         call. = FALSE)
  invisible(TRUE)
}

#' Apply per-run overrides to a loaded configuration
#'
#' @param config The configuration list, as read from the YAML files.
#' @param overrides See the `config_overrides` argument of [run_pipeline()].
#'
#' @return `config` with the overrides applied. The applied overrides are
#'   attached as the `"overrides"` attribute (a list of `path`/`value`
#'   entries) so they can be logged once logging is set up.
#' @noRd
apply_config_overrides = function(config, overrides) {
  entries = normalize_config_overrides(overrides, config)
  for (e in entries)
    config = set_config_value(config, e$path, e$value)
  attr(config, "overrides") = entries
  config
}

# Whether the user explicitly overrode the value at `key` (dotted path).
config_overridden = function(config, key) {
  entries = attr(config, "overrides")
  any(vapply(entries, function(e) identical(paste(e$path, collapse = "."), key),
             logical(1)))
}

# Logs every applied override (as a warning for the ones that affect
# master_dir's shared data) and, given a project_dir, writes the full
# effective configuration there so the settings behind a run's results can
# always be recovered later.
log_config_overrides = function(config, project_dir = NULL) {
  entries = attr(config, "overrides")
  if (length(entries) > 0) {
    shared = config_shared_state_prefixes()
    for (e in entries) {
      key = paste(e$path, collapse = ".")
      val = if (is.null(e$value)) "null" else paste(e$value, collapse = ",")
      msg = paste0("Config override for this run: ", key, " = ", val)
      is_shared = any(key == shared | startsWith(key, paste0(shared, ".")))
      if (is_shared) {
        logger::log_warn(paste0(
          msg, " (this setting affects results stored in master_dir, which ",
          "will now mix results produced with different settings)"))
      } else {
        logger::log_info(msg)
      }
    }
  }

  if (!is.null(project_dir) && dir.exists(project_dir)) {
    f = file.path(project_dir, paste0(
      "TB-PRISM_config_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".yml"))
    effective = config
    attr(effective, "overrides") = NULL
    yaml::write_yaml(effective, f)
    logger::log_info(paste("Configuration used for this run saved to", f))
  }
  invisible(NULL)
}
