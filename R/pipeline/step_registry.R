# The step-selection layer for run_pipeline(): which steps exist, their
# display names for logging, the standard run order, named groups of them,
# and resolving a user's `steps` argument (a mix of step names and group
# names) into the final, correctly-ordered set of steps to run.
#
# Steps always run in this fixed, canonical order regardless of how the
# caller lists them in `steps` - several have real dependencies on each
# other (MTBseq must run before resistance, etc.), so only *which* steps
# run is configurable, never their relative order.

#' The standard sequence of steps [run_pipeline()] runs by default
#'
#' @return Character vector of step names, in run order.
#' @export
default_steps = function() {
  c("new_seqrun", "fastqc", "quality_trim", "read_taxonomy", "map", "mtbseq",
    "comparative_analysis", "cluster_detection", "resistance",
    "write_reports", "delete_temp_dirs")
}

#' Steps available but not run unless explicitly requested
#'
#' Unlike [default_steps()], these are not part of a normal sequencing-run
#' pipeline call - they need their own extra arguments to [run_pipeline()]
#' (`build_mst` needs `sample_ids_file`/`output_dir`; `remove_sample` needs
#' `sample_ids`).
#'
#' @return Character vector of step names.
#' @export
optional_steps = function() {
  c("build_mst", "remove_sample")
}

#' Named groups of steps, for selecting several at once by one name
#'
#' Pass a group name anywhere in [run_pipeline()]'s `steps` argument to run
#' every step in that group; group names and individual step names can be
#' mixed freely in the same call.
#'
#' @return A named list of character vectors of step names.
#' @export
step_groups = function() {
  list(
    full     = default_steps(),
    qc       = c("new_seqrun", "fastqc", "quality_trim", "read_taxonomy"),
    mapping  = c("map", "mtbseq"),
    analysis = c("comparative_analysis", "cluster_detection", "resistance"),
    reporting = c("write_reports", "delete_temp_dirs")
  )
}

# Display names used when logging each step's start/end (run_step()).
step_display_names = function() {
  c(
    new_seqrun            = "New sequencing run",
    fastqc                = "FastQC",
    quality_trim          = "Quality trimming",
    read_taxonomy         = "Read taxonomy",
    map                   = "Map to reference genome",
    mtbseq                = "MTBseq",
    comparative_analysis  = "Comparative analysis",
    cluster_detection     = "Cluster detection",
    resistance            = "Resistance",
    write_reports         = "Write reports",
    delete_temp_dirs      = "Deleting unnecessary files",
    build_mst             = "Build minimum spanning tree",
    remove_sample         = "Remove sample"
  )
}

# Expands any group names in `steps` into their member step names, mixes
# them with any individual step names also given, drops duplicates, and
# returns the result in the fixed canonical order (default_steps() then
# optional_steps()) - never in whatever order the caller listed them.
# Errors clearly if a name is neither a known step nor a known group.
resolve_steps = function(steps) {
  groups = step_groups()
  known_steps = c(default_steps(), optional_steps())

  expanded = unlist(lapply(steps, function(s) {
    if (s %in% names(groups)) groups[[s]] else s
  }))
  expanded = unique(expanded)

  unknown = setdiff(expanded, known_steps)
  if (length(unknown) > 0)
    stop("Unknown step or group name(s): ", paste(unknown, collapse = ", "),
        ".\nValid steps: ", paste(known_steps, collapse = ", "),
        ".\nValid groups: ", paste(names(groups), collapse = ", "))

  known_steps[known_steps %in% expanded]
}
