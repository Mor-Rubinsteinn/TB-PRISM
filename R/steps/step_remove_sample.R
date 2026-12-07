#' Remove a sample from the shared, cross-run records
#'
#' An optional step, not part of the standard [run_pipeline()] sequence.
#' Completely removes one or more samples from every file/table that
#' combines information across multiple projects: the resistance report
#' archive, the comparative-analysis sample lists and per-draft-level
#' files, the cluster tables, the cross-run taxonomy summary, and the
#' sample-mutation table.
#'
#' The sample's own project directory is never touched - only the shared
#' records in `master_dir` are affected. The mutation/variant catalogs
#' (`local.vcf`/`local_catalog.tab`) are never touched either, since a
#' mutation this sample contributed may still be relevant to other samples.
#' The permanent sample index (`sample_directory.tsv`) keeps its row for
#' this sample forever, but its `removed` column is set to `"removed"`.
#'
#' Before touching anything, this builds a complete list of exactly what
#' would be deleted or edited and asks for explicit confirmation.
#'
#' @param config Named list of pipeline configuration loaded from the YAML
#'   files in `inst/dependencies/` (see [load_config()]).
#' @param sample_ids Character vector of one or more sample IDs to remove.
#'
#' @return Invisibly returns `NULL`.
#' @export
step_remove_sample = function(config, sample_ids) {
  step_name = "Step: Remove sample"

  plan = find_sample_removal_targets(sample_ids, config)

  if (plan_is_empty(plan)) {
    logger::log_info("No records found for: ", paste(sample_ids, collapse = ", "),
                     ". Nothing to remove.")
    return(invisible())
  }

  msg = describe_removal_plan(plan)
  logger::log_info(msg)

  answer = ask_user(msg = msg, options = c("Yes, remove", "No, cancel"), step = step_name,
                    default = "No, cancel")
  if (answer != "Yes, remove") {
    logger::log_info("Removal cancelled by user.")
    return(invisible())
  }

  execute_removal_plan(plan, config)
  logger::log_info("Removed sample(s) from shared records: ", paste(sample_ids, collapse = ", "))
  invisible(NULL)
}
